#!/usr/bin/env python3
"""Jointly replace two dyadic decoder states by one quadratic state cell.

For a closure-correct two-state cut of the verified r=10 inverse decoder,
this model chooses simultaneously:

* one arbitrary Boolean state on every reachable semantic row;
* an exact affine decoder modulo ``2**r`` using that state; and
* an integer, globally nonnegative quadratic cell whose unique reachable
  zero selects that state.

The cell is allowed to read every surviving DAG coordinate.  Nonnegativity is
enforced on its complete local Boolean cube, so adding it to the surviving
technology penalties is compositionally sound.  A verified hit replaces two
states by one and therefore gives ``2*(r-1)+5 = 23`` radix variables at r=10.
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


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import qubo_features  # noqa: E402
from scripts.derive_dyadic_compact_state_lift import (  # noqa: E402
  solve_modular_affine_weights,
)
from scripts.derive_dyadic_quadratic_gate_lift import Signal, verify  # noqa: E402
from scripts.search_dyadic_quotient_module_cells import _compile_case  # noqa: E402


def _energy(coefficients: tuple[int, ...], bits: tuple[int, ...]) -> int:
  return sum(value * feature for value, feature in zip(
    coefficients, qubo_features(bits),
  ))


def _integerize(values, maximum_denominator: int = 1_000_000) -> tuple[int, ...]:
  fractions = [Fraction(float(value)).limit_denominator(maximum_denominator)
               for value in values]
  denominator = 1
  for value in fractions:
    denominator = lcm(denominator, value.denominator)
  integers = [value.numerator * (denominator // value.denominator)
              for value in fractions]
  divisor = 0
  for value in integers:
    divisor = gcd(divisor, abs(value))
  if not divisor:
    raise ValueError("zero coefficient vector")
  return tuple(value // divisor for value in integers)


def search(
    exponent: int, removal_count: int, removal_index: int, coefficient_cap: int,
    timeout: float, threads: int, seed: int,
    integer_coefficients: bool = False, optimize_maxq: bool = False,
) -> dict:
  import gurobipy as gp
  from gurobipy import GRB

  started = time.monotonic()
  source, survivors, removed, _quotient, _syndrome, _full = _compile_case(
    exponent, removal_count, removal_index,
  )
  rows = 1 << (exponent - 1)
  modulus = 1 << exponent
  local_count = len(survivors)
  variable_count = local_count + 1
  coefficient_count = 1 + variable_count + variable_count * (variable_count - 1) // 2

  # Complete local cube for a globally nonnegative technology cell.
  cube = np.arange(1 << variable_count, dtype=np.uint32)
  cube_bits = ((cube[:, None] >> np.arange(
    variable_count - 1, -1, -1, dtype=np.uint32,
  )) & 1).astype(np.int8)
  feature_columns = [np.ones(len(cube_bits), dtype=np.int8)]
  feature_columns.extend(cube_bits[:, index] for index in range(variable_count))
  feature_columns.extend(
    cube_bits[:, first] * cube_bits[:, second]
    for first in range(variable_count)
    for second in range(first + 1, variable_count)
  )
  feature_matrix = sparse.csr_matrix(np.column_stack(feature_columns))

  model = gp.Model("joint-dyadic-scalar-replacement")
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.TimeLimit = timeout
  model.Params.Seed = seed
  model.Params.MIPFocus = 1
  q = model.addMVar(
    coefficient_count, lb=-coefficient_cap, ub=coefficient_cap,
    vtype=GRB.INTEGER if integer_coefficients else GRB.CONTINUOUS, name="q",
  )
  model.addMConstr(feature_matrix, q, GRB.GREATER_EQUAL,
                   np.zeros(len(cube_bits)))

  offset = model.addVar(vtype=GRB.INTEGER, lb=0, ub=modulus - 1,
                        name="offset")
  weights = model.addVars(local_count, vtype=GRB.INTEGER,
                          lb=0, ub=modulus - 1, name="weight")
  # Complementing the new state maps b to -b and adjusts the offset.  Keep
  # the canonical half of that exact symmetry.
  state_weight = model.addVar(vtype=GRB.INTEGER, lb=1, ub=modulus // 2,
                              name="state_weight")
  state = model.addVars(rows, vtype=GRB.BINARY, name="state")
  weighted_state = model.addVars(rows, vtype=GRB.INTEGER,
                                 lb=0, ub=modulus // 2,
                                 name="weighted_state")
  carries = model.addVars(rows, vtype=GRB.INTEGER, lb=0,
                          ub=local_count + 2, name="carry")

  reachable_patterns = []
  targets = []
  for row in range(rows):
    pattern = tuple((signal.column >> row) & 1 for signal in survivors)
    reachable_patterns.append(pattern)
    target = pow(1 + 2 * row, -1, modulus)
    targets.append(target)
    model.addConstr(weighted_state[row] <= state_weight)
    model.addConstr(weighted_state[row] <= (modulus // 2) * state[row])
    model.addConstr(
      weighted_state[row] >= state_weight
      - (modulus // 2) * (1 - state[row])
    )
    model.addConstr(
      offset + gp.quicksum(
        bit * weights[index] for index, bit in enumerate(pattern) if bit
      ) + weighted_state[row] - modulus * carries[row] == target
    )

    feature0 = qubo_features((*pattern, 0))
    feature1 = qubo_features((*pattern, 1))
    energy0 = gp.quicksum(value * q[index]
                          for index, value in enumerate(feature0) if value)
    energy1 = gp.quicksum(value * q[index]
                          for index, value in enumerate(feature1) if value)
    model.addGenConstrIndicator(state[row], False, energy0 == 0)
    model.addGenConstrIndicator(state[row], False, energy1 >= 1)
    model.addGenConstrIndicator(state[row], True, energy1 == 0)
    model.addGenConstrIndicator(state[row], True, energy0 >= 1)

  maximum = model.addVar(lb=0, ub=coefficient_cap, name="maximum_q")
  for index in range(coefficient_count):
    model.addConstr(maximum >= q[index])
    model.addConstr(maximum >= -q[index])
  model.setObjective(maximum if optimize_maxq else 0.0, GRB.MINIMIZE)

  # Exact positive control / warm start: with a one-state cut, the deleted
  # source state and its known scalar AND/majority graph are a complete
  # incumbent.  This both validates the joint formulation and prevents the
  # solver from spending its whole bound merely discovering feasibility.
  if len(removed) == 1:
    deleted = source[removed[0]]
    source_solution = solve_modular_affine_weights(exponent, source)
    if source_solution is None:
      raise AssertionError("verified source decoder disappeared")
    source_offset, source_weights = source_solution
    old_to_survivor = {
      old: new for new, old in enumerate(
        index for index in range(len(source)) if index not in set(removed)
      )
    }
    b = int(source_weights[removed[0]]) % modulus
    complement = b > modulus // 2
    if complement:
      source_offset = (source_offset + b) % modulus
      b = modulus - b
    state_weight.Start = b
    offset.Start = source_offset
    for old, new in old_to_survivor.items():
      weights[new].Start = int(source_weights[old]) % modulus
    for row in range(rows):
      z = (deleted.column >> row) & 1
      if complement:
        z ^= 1
      state[row].Start = z
      weighted_state[row].Start = b * z
      represented = source_offset + sum(
        int(source_weights[old]) * ((source[old].column >> row) & 1)
        for old in old_to_survivor
      ) + b * z
      carries[row].Start = (represented - targets[row]) // modulus

    # Build the known small graph in global coefficient order.  Truth-table
    # codes use the source gate's literal phases.
    from scripts.derive_dyadic_compact_state_lift import synthesize_ideal_graph
    parents = tuple(old_to_survivor[parent] for parent in deleted.inputs)
    truth = 0
    for raw in itertools.product((0, 1), repeat=len(parents)):
      phased = tuple(bit ^ phase for bit, phase in zip(raw, deleted.phases))
      value = (
        int(all(phased)) if deleted.kind == "and" else
        int(sum(phased) >= 2)
      )
      if complement:
        value ^= 1
      pattern = sum(bit << index for index, bit in enumerate(raw))
      truth |= value << pattern
    graph = synthesize_ideal_graph(len(parents), truth, coefficient_cap)
    if graph is None:
      raise AssertionError("known scalar source graph was not synthesized")
    for value in q:
      value.Start = 0
    small = graph.coefficients
    # small order: linears, lex pairs, constant.
    q[0].Start = small[-1]
    variables = (*parents, local_count)
    for index, variable in enumerate(variables):
      q[1 + variable].Start = small[index]
    small_position = len(variables)
    for first in range(len(variables)):
      for second in range(first + 1, len(variables)):
        left, right = sorted((variables[first], variables[second]))
        pair_position = (
          1 + variable_count
          + left * (2 * variable_count - left - 1) // 2
          + (right - left - 1)
        )
        q[pair_position].Start = small[small_position]
        small_position += 1
    maximum.Start = graph.maximum_coefficient
  model.optimize()

  metadata = {
    "status_code": int(model.Status),
    "solution_count": int(model.SolCount),
    "runtime_seconds": float(model.Runtime),
    "node_count": float(model.NodeCount),
    "objective_bound": float(model.ObjBound) if model.SolCount else None,
  }
  if not model.SolCount:
    status = "infeasible" if model.Status == GRB.INFEASIBLE else "unknown"
    model.dispose()
    return {
      "format": "cryptoqubo.joint-dyadic-scalar-replacement.v1",
      "status": status, "verified": False, "exponent": exponent,
      "removal_count": removal_count,
      "removal_index": removal_index, "removed_indices": list(removed),
      "removed_names": [source[index].name for index in removed],
      "survivor_count": local_count, "coefficient_cap": coefficient_cap,
      "solver": metadata, "elapsed_seconds": time.monotonic() - started,
    }

  coefficients = (
    tuple(int(round(value)) for value in q.X)
    if integer_coefficients else _integerize(q.X)
  )
  state_bits = tuple(int(round(state[row].X)) for row in range(rows))
  decoder = (
    int(round(offset.X)),
    *(int(round(weights[index].X)) for index in range(local_count)),
    int(round(state_weight.X)),
  )
  # Independent exact verification of the complete cube, reachable graph,
  # and modular inverse decoder.
  if min(_energy(coefficients, tuple(map(int, bits))) for bits in cube_bits) < 0:
    raise AssertionError("emitted cell is negative on its local cube")
  for row, (pattern, target) in enumerate(zip(reachable_patterns, targets)):
    z = state_bits[row]
    if _energy(coefficients, (*pattern, z)) != 0:
      raise AssertionError("selected state is not a zero")
    if _energy(coefficients, (*pattern, 1 - z)) < 1:
      raise AssertionError("opposite state lacks unit gap")
    represented = decoder[0] + sum(
      bit * weight for bit, weight in zip((*pattern, z), decoder[1:])
    )
    if represented % modulus != target:
      raise AssertionError("decoder failed exact modular verification")
  new_signal = Signal(
    "joint_scalar_replacement",
    sum(bit << row for row, bit in enumerate(state_bits)),
    decoder[-1], "joint_scalar", tuple(range(local_count)), (),
  )
  updated = [
    Signal(signal.name, signal.column, decoder[index + 1], signal.kind,
           signal.inputs, signal.phases)
    for index, signal in enumerate(survivors)
  ] + [new_signal]
  verify(exponent, decoder[0], updated)
  payload = {
    "format": "cryptoqubo.joint-dyadic-scalar-replacement.v1",
    "status": "sat", "verified": True, "exponent": exponent,
    "removal_count": removal_count,
    "removal_index": removal_index, "removed_indices": list(removed),
    "removed_names": [source[index].name for index in removed],
    "survivor_count": local_count, "coefficient_cap": coefficient_cap,
    "integer_coefficients_in_search": integer_coefficients,
    "optimized_maxq_in_search": optimize_maxq,
    "total_radix_variables": 2 * (exponent - 1)
    + sum(signal.kind != "input" for signal in updated),
    "offset": decoder[0], "decoder_weights": list(decoder[1:]),
    "state_column": new_signal.column,
    "cell_coefficients": list(coefficients),
    "maximum_absolute_coefficient": max(map(abs, coefficients)),
    "nnz": sum(value != 0 for value in coefficients),
    "solver": metadata, "elapsed_seconds": time.monotonic() - started,
  }
  model.dispose()
  return payload


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--exponent", type=int, default=10)
  parser.add_argument("--removal-count", type=int, default=2)
  parser.add_argument("--removal-index", type=int, required=True)
  parser.add_argument("--coefficient-cap", type=int, default=64)
  parser.add_argument("--timeout", type=float, default=600)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--seed", type=int, default=20260818)
  parser.add_argument("--integer-coefficients", action="store_true")
  parser.add_argument("--optimize-maxq", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(
    args.exponent, args.removal_count, args.removal_index, args.coefficient_cap,
    args.timeout, args.threads, args.seed,
    args.integer_coefficients, args.optimize_maxq,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload.get(key) for key in (
    "status", "verified", "removal_index", "total_radix_variables",
    "maximum_absolute_coefficient", "nnz", "elapsed_seconds",
  )}))


if __name__ == "__main__":
  main()
