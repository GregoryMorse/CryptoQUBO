#!/usr/bin/env python3
"""Logic-Benders search for a two-for-one dyadic scalar replacement.

The master generates an exact affine modular decoder with one replacement
state.  The theory oracle asks whether that state has a globally nonnegative
quadratic graph over the surviving DAG coordinates.  An infeasible oracle IIS
identifies only the semantic labels needed for the contradiction; the master
then receives a sound partial no-good over that core.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import itertools
import json
from math import gcd, lcm
from pathlib import Path
import sys
import time

import numpy as np
from scipy import sparse
from scipy.optimize import linprog


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import qubo_features  # noqa: E402
from scripts.derive_dyadic_compact_state_lift import (  # noqa: E402
  solve_modular_affine_weights,
)
from scripts.derive_dyadic_quadratic_gate_lift import Signal, verify  # noqa: E402
from scripts.search_dyadic_quotient_module_cells import _compile_case  # noqa: E402


def _integerize(values, maximum_denominator: int = 1_000_000) -> tuple[int, ...]:
  rationals = [Fraction(float(value)).limit_denominator(maximum_denominator)
               for value in values]
  denominator = 1
  for value in rationals:
    denominator = lcm(denominator, value.denominator)
  integers = [value.numerator * (denominator // value.denominator)
              for value in rationals]
  divisor = 0
  for value in integers:
    divisor = gcd(divisor, abs(value))
  if not divisor:
    raise ValueError("zero QUBO")
  return tuple(value // divisor for value in integers)


def _energy(coefficients, bits) -> int:
  return sum(c * f for c, f in zip(coefficients, qubo_features(tuple(bits))))


def _decoder_seed(exponent, source, survivors, removed):
  """Return the first decoder from a Boolean function of the two old states."""
  rows = 1 << (exponent - 1)
  first, second = (source[index].column for index in removed)
  for code in range(1, 15):
    column = 0
    for row in range(rows):
      pattern = ((first >> row) & 1) | (((second >> row) & 1) << 1)
      column |= ((code >> pattern) & 1) << row
    solution = solve_modular_affine_weights(
      exponent, [*survivors, Signal("seed", column, 0, "candidate")],
    )
    if solution is not None:
      return code, column, solution
  return None


def _oracle(
    patterns: tuple[tuple[int, ...], ...], labels: tuple[int, ...],
    feature_matrix, timeout: float,
):
  import gurobipy as gp
  from gurobipy import GRB

  variable_count = len(patterns[0]) + 1
  coefficient_count = feature_matrix.shape[1]
  model = gp.Model("dyadic-scalar-exposure-oracle")
  model.Params.OutputFlag = 0
  model.Params.Threads = 1
  model.Params.TimeLimit = max(0.01, timeout)
  model.Params.DualReductions = 0
  model.Params.InfUnbdInfo = 1
  q = model.addMVar(coefficient_count, lb=-GRB.INFINITY, name="q")
  global_constraints = model.addMConstr(
    feature_matrix, q, GRB.GREATER_EQUAL,
    np.zeros(feature_matrix.shape[0]), name="global",
  )
  del global_constraints
  selected = []
  opposite = []
  for row, (pattern, label) in enumerate(zip(patterns, labels)):
    selected_features = qubo_features((*pattern, label))
    opposite_features = qubo_features((*pattern, 1 - label))
    selected.append(model.addConstr(
      gp.quicksum(value * q[index]
                  for index, value in enumerate(selected_features) if value)
      == 0, name=f"selected_{row}",
    ))
    opposite.append(model.addConstr(
      gp.quicksum(value * q[index]
                  for index, value in enumerate(opposite_features) if value)
      >= 1, name=f"opposite_{row}",
    ))
  model.setObjective(0.0)
  model.optimize()
  if model.SolCount:
    coefficients = _integerize(q.X)
    model.dispose()
    return "sat", coefficients, ()
  if model.Status == GRB.INFEASIBLE:
    core = tuple(
      row for row in range(len(patterns))
      if abs(float(selected[row].FarkasDual)) > 1e-9
      or abs(float(opposite[row].FarkasDual)) > 1e-9
    )
    model.dispose()
    if not core:
      core = tuple(range(len(patterns)))
    # Independently re-solve the claimed semantic support.  A cut is emitted
    # only when global nonnegativity plus this partial label assignment is
    # itself infeasible; otherwise fall back to the complete-chart no-good.
    def validates(rows):
      inequalities = [-feature_matrix]
      bounds = [np.zeros(feature_matrix.shape[0])]
      equalities = []
      for row in rows:
        pattern, label = patterns[row], labels[row]
        equalities.append(qubo_features((*pattern, label)))
        inequalities.append(sparse.csr_matrix([-
          np.asarray(qubo_features((*pattern, 1 - label)), dtype=float)
        ]))
        bounds.append(np.asarray([-1.0]))
      result = linprog(
        np.zeros(coefficient_count),
        A_ub=sparse.vstack(inequalities), b_ub=np.concatenate(bounds),
        A_eq=sparse.csr_matrix(np.asarray(equalities, dtype=float)),
        b_eq=np.zeros(len(rows)), bounds=[(None, None)] * coefficient_count,
        method="highs",
      )
      return result.status == 2
    if not validates(core):
      core = tuple(range(len(patterns)))
      if not validates(core):
        raise AssertionError("oracle infeasibility did not revalidate")
    return "infeasible", None, core
  model.dispose()
  return "unknown", None, ()


def search(args) -> dict:
  import gurobipy as gp
  from gurobipy import GRB

  started = time.monotonic()
  source, survivors, removed, _quotient, _syndrome, _full = _compile_case(
    args.exponent, 2, args.removal_index,
  )
  rows = 1 << (args.exponent - 1)
  modulus = 1 << args.exponent
  patterns = tuple(
    tuple((signal.column >> row) & 1 for signal in survivors)
    for row in range(rows)
  )
  targets = tuple(pow(1 + 2 * row, -1, modulus) for row in range(rows))
  local_count = len(survivors)
  variable_count = local_count + 1
  cube = np.arange(1 << variable_count, dtype=np.uint32)
  bits = ((cube[:, None] >> np.arange(
    variable_count - 1, -1, -1, dtype=np.uint32,
  )) & 1).astype(np.int8)
  feature_columns = [np.ones(len(bits), dtype=np.int8)]
  feature_columns.extend(bits[:, index] for index in range(variable_count))
  feature_columns.extend(
    bits[:, first] * bits[:, second]
    for first in range(variable_count)
    for second in range(first + 1, variable_count)
  )
  feature_matrix = sparse.csr_matrix(np.column_stack(feature_columns))

  master = gp.Model("dyadic-scalar-decoder-master")
  master.Params.OutputFlag = 0
  master.Params.Threads = args.threads
  master.Params.MIPFocus = 1
  master.Params.Seed = args.seed
  offset = master.addVar(vtype=GRB.INTEGER, lb=0, ub=modulus - 1,
                         name="offset")
  weights = master.addVars(local_count, vtype=GRB.INTEGER,
                           lb=0, ub=modulus - 1, name="weight")
  state_weight = master.addVar(vtype=GRB.INTEGER, lb=1, ub=modulus // 2,
                               name="state_weight")
  state = master.addVars(rows, vtype=GRB.BINARY, name="state")
  product = master.addVars(rows, vtype=GRB.INTEGER, lb=0,
                           ub=modulus // 2, name="product")
  carry = master.addVars(rows, vtype=GRB.INTEGER, lb=0,
                         ub=local_count + 2, name="carry")
  for row, (pattern, target) in enumerate(zip(patterns, targets)):
    master.addConstr(product[row] <= state_weight)
    master.addConstr(product[row] <= (modulus // 2) * state[row])
    master.addConstr(product[row] >= state_weight
                     - (modulus // 2) * (1 - state[row]))
    master.addConstr(
      offset + gp.quicksum(
        bit * weights[index] for index, bit in enumerate(pattern) if bit
      ) + product[row] - modulus * carry[row] == target
    )
  master.setObjective(0.0)

  imported_cuts = 0
  for import_path in args.import_cuts:
    payload = json.loads(import_path.read_text(encoding="utf-8"))
    if int(payload.get("removal_index", -1)) != args.removal_index:
      raise ValueError("imported cut record belongs to another removal index")
    for number, record in enumerate(payload.get("cuts", ())):
      core = tuple(map(int, record["rows"]))
      labels = tuple(map(int, record["labels"]))
      master.addConstr(gp.quicksum(
        state[row] if label else 1 - state[row]
        for row, label in zip(core, labels)
      ) <= len(core) - 1, name=f"imported_cut_{imported_cuts}_{number}")
      imported_cuts += 1

  seed_record = _decoder_seed(args.exponent, source, survivors, removed)
  if seed_record is not None:
    _code, seed_column, solution = seed_record
    seed_offset, seed_weights = solution
    b = int(seed_weights[-1]) % modulus
    complement = b > modulus // 2
    if complement:
      seed_offset = (seed_offset + b) % modulus
      b = modulus - b
    offset.Start = seed_offset
    state_weight.Start = b
    for index in range(local_count):
      weights[index].Start = int(seed_weights[index]) % modulus
    for row, target in enumerate(targets):
      label = (seed_column >> row) & 1
      if complement:
        label ^= 1
      state[row].Start = label
      product[row].Start = b * label
      represented = seed_offset + sum(
        int(seed_weights[index]) * bit
        for index, bit in enumerate(patterns[row])
      ) + b * label
      carry[row].Start = (represented - target) // modulus

  cores = []
  core_records = []
  oracle_seconds = 0.0
  candidates = 0
  best_core = rows
  hit = None
  termination = "iteration/time bound"
  for iteration in range(1, args.maximum_iterations + 1):
    remaining = args.timeout - (time.monotonic() - started)
    if remaining <= 0:
      break
    master.Params.TimeLimit = max(0.01, remaining)
    master.optimize()
    if not master.SolCount:
      termination = (
        "master infeasible" if master.Status == GRB.INFEASIBLE
        else "master stopped without incumbent"
      )
      break
    labels = tuple(int(round(state[row].X)) for row in range(rows))
    candidates += 1
    oracle_started = time.monotonic()
    status, coefficients, core = _oracle(
      patterns, labels, feature_matrix,
      args.timeout - (time.monotonic() - started),
    )
    oracle_seconds += time.monotonic() - oracle_started
    if status == "unknown":
      termination = "oracle timeout"
      break
    if status == "sat":
      # Independent exact complete-cube and semantic audit.
      if min(_energy(coefficients, row) for row in bits) < 0:
        raise AssertionError("rationalized oracle QUBO is negative")
      for row, (pattern, label) in enumerate(zip(patterns, labels)):
        if _energy(coefficients, (*pattern, label)) != 0:
          raise AssertionError("selected label is not exactly zero")
        if _energy(coefficients, (*pattern, 1 - label)) < 1:
          raise AssertionError("opposite label has no exact gap")
      decoder = (
        int(round(offset.X)),
        *(int(round(weights[index].X)) for index in range(local_count)),
        int(round(state_weight.X)),
      )
      column = sum(label << row for row, label in enumerate(labels))
      updated = [
        Signal(signal.name, signal.column, decoder[index + 1], signal.kind,
               signal.inputs, signal.phases)
        for index, signal in enumerate(survivors)
      ] + [Signal("joint_scalar_replacement", column, decoder[-1],
                  "joint_scalar", tuple(range(local_count)), ())]
      verify(args.exponent, decoder[0], updated)
      hit = {
        "total_radix_variables": 2 * (args.exponent - 1)
        + sum(signal.kind != "input" for signal in updated),
        "offset": decoder[0], "decoder_weights": list(decoder[1:]),
        "state_column": column, "cell_coefficients": list(coefficients),
        "maximum_absolute_coefficient": max(map(abs, coefficients)),
        "nnz": sum(value != 0 for value in coefficients),
      }
      termination = "verified quadratic replacement found"
      break
    best_core = min(best_core, len(core))
    cores.append(len(core))
    core_records.append({
      "rows": list(core), "labels": [labels[row] for row in core],
    })
    master.addConstr(gp.quicksum(
      state[row] if labels[row] else 1 - state[row] for row in core
    ) <= len(core) - 1, name=f"iis_cut_{iteration}")
    master.update()

  master.dispose()
  return {
    "format": "cryptoqubo.joint-dyadic-scalar-benders.v1",
    "status": "sat" if hit else "unknown",
    "verified": hit is not None, "exponent": args.exponent,
    "removal_index": args.removal_index, "removed_indices": list(removed),
    "removed_names": [source[index].name for index in removed],
    "seed_truth_code": seed_record[0] if seed_record else None,
    "seed_decoder_exists": seed_record is not None,
    "candidates": candidates, "iis_cuts": len(cores),
    "imported_cuts": imported_cuts, "cuts": core_records,
    "core_size_min": min(cores) if cores else None,
    "core_size_max": max(cores) if cores else None,
    "core_size_mean": sum(cores) / len(cores) if cores else None,
    "oracle_seconds": oracle_seconds,
    "elapsed_seconds": time.monotonic() - started,
    "termination": termination, "result": hit,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--exponent", type=int, default=10)
  parser.add_argument("--removal-index", type=int, required=True)
  parser.add_argument("--timeout", type=float, default=600)
  parser.add_argument("--maximum-iterations", type=int, default=1000)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--seed", type=int, default=20260818)
  parser.add_argument("--import-cuts", type=Path, action="append", default=[])
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(args)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "removal_index", "seed_decoder_exists",
    "candidates", "iis_cuts", "core_size_min", "elapsed_seconds",
    "termination",
  )}))


if __name__ == "__main__":
  main()
