#!/usr/bin/env python3
"""Direct losslessly normalized MILP for zero-auxiliary radix multiplication.

CEGAR alternates between a discrete codebook master and a continuous QUBO
feasibility oracle.  For small visible widths that round-trip can cost more
than solving the complete disjunction once.  This script puts every semantic
representative selector and every quadratic coefficient in one Gurobi model.

The coefficient normalization is lossless.  For a nonzero nonnegative QUBO,
its hypercube average ``C`` is positive and every spin Fourier coefficient has
absolute value at most ``C``.  Dividing by ``C`` fixes the constant to one and
bounds every linear/pair coupling by one.  The model then maximizes the
invalid-row margin and stops as soon as any requested positive margin is found.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path
import sys
from typing import Sequence

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import numpy as np
from scipy.sparse import bmat, coo_array, csr_array

from sat_qubo.multiplication_qubo import (
  ExistentialBandRadixMultiplicationProblem,
  ExistentialRadixMultiplicationProblem,
)
from sat_qubo.modular_qubo import qubo_energy
from scripts.scan_modular_square_bases import parse_basis
from scripts.search_complement_modular_qubo import _integerize
from scripts.search_modular_codebook_cegar import CodebookCegar


def spin_feature_matrix(bits: np.ndarray) -> np.ndarray:
  """Return degree-one/two spin features, excluding the constant."""
  bits = np.asarray(bits, dtype=np.int8)
  if bits.ndim != 2:
    raise ValueError("bits must be a two-dimensional array")
  spins = 2 * bits - 1
  rows, variables = spins.shape
  result = np.empty(
    (rows, variables + variables * (variables - 1) // 2), dtype=np.int8
  )
  result[:, :variables] = spins
  column = variables
  for first in range(variables):
    for second in range(first + 1, variables):
      result[:, column] = spins[:, first] * spins[:, second]
      column += 1
  return result


def spin_to_boolean_qubo(
    couplings: Sequence[float], variables: int
) -> tuple[float, ...]:
  """Convert ``1 + h*s + J*s*s`` to the repository's Boolean QUBO order."""
  expected = variables + variables * (variables - 1) // 2
  if len(couplings) != expected:
    raise ValueError(f"expected {expected} spin coefficients")
  fields = tuple(map(float, couplings[:variables]))
  linear = [2.0 * field for field in fields]
  quadratic = []
  constant = 1.0 - sum(fields)
  position = variables
  for first in range(variables):
    for second in range(first + 1, variables):
      coupling = float(couplings[position])
      position += 1
      constant += coupling
      linear[first] -= 2.0 * coupling
      linear[second] -= 2.0 * coupling
      quadratic.append(4.0 * coupling)
  return tuple((*linear, *quadratic, constant))


def boolean_to_normalized_spin(
    coefficients: Sequence[float], variables: int
) -> tuple[float, ...]:
  """Convert a nonnegative Boolean QUBO to constant-one spin coordinates."""
  expected = variables + variables * (variables - 1) // 2 + 1
  if len(coefficients) != expected:
    raise ValueError(f"expected {expected} Boolean coefficients")
  linear = tuple(map(float, coefficients[:variables]))
  fields = [value / 2.0 for value in linear]
  pairs = []
  constant = float(coefficients[-1]) + sum(linear) / 2.0
  position = variables
  for first in range(variables):
    for second in range(first + 1, variables):
      value = float(coefficients[position])
      position += 1
      constant += value / 4.0
      fields[first] += value / 4.0
      fields[second] += value / 4.0
      pairs.append(value / 4.0)
  if constant <= 0:
    raise ValueError("a normalized nonzero QUBO must have positive average")
  return tuple(value / constant for value in (*fields, *pairs))


def save(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def restrict_to_canonical_output(problem, groups, policy: str):
  """Keep one product word shared by every factorization of that product."""
  if policy == "any":
    return groups
  output_width = len(problem.output_basis)
  representations: dict[int, set[tuple[int, ...]]] = {}
  for semantic, rows in groups.items():
    output = semantic[2]
    representations.setdefault(output, set()).update(
      tuple(map(int, row[-output_width:])) for row in rows
    )
  def key(row: tuple[int, ...]):
    if policy == "lexicographic":
      return row
    if policy == "reverse_lexicographic":
      return tuple(-bit for bit in row)
    if policy == "minimum_hamming":
      return (sum(row), row)
    if policy == "maximum_hamming":
      return (-sum(row), row)
    raise ValueError(f"unknown output-code policy {policy!r}")
  selected = {
    output: min(rows, key=key) for output, rows in representations.items()
  }
  restricted = {
    semantic: tuple(
      row for row in rows
      if tuple(map(int, row[-output_width:])) == selected[semantic[2]]
    )
    for semantic, rows in groups.items()
  }
  if any(not rows for rows in restricted.values()):
    raise AssertionError("canonical output restriction emptied a semantic fiber")
  return restricted


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--first-maximum", type=int, required=True)
  parser.add_argument("--second-maximum", type=int, required=True)
  parser.add_argument("--first-minimum", type=int, default=0)
  parser.add_argument("--second-minimum", type=int, default=0)
  parser.add_argument("--first-step", type=int, default=1)
  parser.add_argument("--second-step", type=int, default=1)
  parser.add_argument("--first-basis", type=parse_basis, required=True)
  parser.add_argument("--second-basis", type=parse_basis, required=True)
  parser.add_argument("--output-basis", type=parse_basis, required=True)
  parser.add_argument(
    "--output-code-policy",
    choices=(
      "any", "lexicographic", "reverse_lexicographic",
      "minimum_hamming", "maximum_hamming",
    ),
    default="any",
    help=(
      "optionally require one product-radix word determined only by the "
      "product value, so the entire output word can later be fixed from N"
    ),
  )
  parser.add_argument("--timeout", type=float, default=1800)
  parser.add_argument("--threads", type=int, default=16)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=32)
  parser.add_argument("--nodefile-start-gb", type=float, default=4)
  parser.add_argument("--seed", type=int, default=31001)
  parser.add_argument("--heuristics", type=float, default=0.5)
  parser.add_argument("--positive-margin-stop", type=float, default=1e-5)
  parser.add_argument(
    "--required-margin",
    type=float,
    help=(
      "solve pure feasibility with this normalized margin lower bound "
      "instead of maximizing the margin"
    ),
  )
  parser.add_argument(
    "--node-limit",
    type=float,
    help=(
      "optional branch-and-bound node limit; one processes only the root "
      "and is useful as a sound upper-bound screen"
    ),
  )
  parser.add_argument("--verbose", action="store_true")
  parser.add_argument(
    "--witness-source",
    type=Path,
    help="compatible partial certificate used only as an incumbent hint",
  )
  parser.add_argument("--checkpoint", type=Path, required=True)
  args = parser.parse_args()
  if (
      args.threads < 1
      or args.timeout <= 0
      or args.positive_margin_stop <= 0
      or args.first_step < 1
      or args.second_step < 1
      or (args.required_margin is not None and args.required_margin <= 0)
  ):
    parser.error("threads, timeout, and positive margin must be positive")

  try:
    import gurobipy as gp
  except ImportError as error:
    raise RuntimeError("gurobipy is required for the direct joint model") from error

  banded = (
    args.first_minimum != 0
    or args.second_minimum != 0
    or args.first_step != 1
    or args.second_step != 1
  )
  problem = (
    ExistentialBandRadixMultiplicationProblem(
      args.first_minimum,
      args.first_maximum,
      args.first_step,
      args.second_minimum,
      args.second_maximum,
      args.second_step,
      args.first_basis,
      args.second_basis,
      args.output_basis,
    )
    if banded else ExistentialRadixMultiplicationProblem(
      args.first_maximum,
      args.second_maximum,
      args.first_basis,
      args.second_basis,
      args.output_basis,
    )
  )
  row_count = 1 << problem.n
  words = np.arange(row_count, dtype=np.uint64)
  shifts = np.arange(problem.n - 1, -1, -1, dtype=np.uint64)
  bits = ((words[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  features = spin_feature_matrix(bits)
  feature_count = features.shape[1]

  first_end = len(problem.first_basis)
  second_end = first_end + len(problem.second_basis)
  first_values = (
    bits[:, :first_end] @ np.asarray(problem.first_basis)
    + args.first_minimum
  )
  second_values = (
    bits[:, first_end:second_end] @ np.asarray(problem.second_basis)
    + args.second_minimum
  )
  output_values = bits[:, second_end:] @ np.asarray(problem.output_basis)
  valid = (
    np.isin(first_values, np.asarray(
      problem.first_values if banded
      else tuple(range(problem.first_maximum + 1))
    ))
    & np.isin(second_values, np.asarray(
      problem.second_values if banded
      else tuple(range(problem.second_maximum + 1))
    ))
    & (output_values == first_values * second_values)
  )

  semantic_groups = restrict_to_canonical_output(
    problem, problem.semantic_groups(), args.output_code_policy
  )
  group_names = tuple(sorted(semantic_groups))
  valid_rows = []
  group_rows = []
  for group, semantic in enumerate(group_names):
    for original in semantic_groups[semantic]:
      row = sum(
        int(bit) << (problem.n - index - 1)
        for index, bit in enumerate(original)
      )
      if not valid[row]:
        raise AssertionError("semantic representative is not globally valid")
      group_rows.append(group)
      valid_rows.append(row)
  valid_rows_array = np.asarray(valid_rows, dtype=int)
  group_matrix = coo_array(
    (
      np.ones(len(valid_rows), dtype=np.int8),
      (np.asarray(group_rows), np.arange(len(valid_rows))),
    ),
    shape=(len(group_names), len(valid_rows)),
  ).tocsr()

  model = gp.Model("normalized_joint_radix_multiplication")
  model.Params.OutputFlag = int(args.verbose)
  model.Params.MIPGap = 0.0
  model.Params.MIPFocus = 1
  model.Params.Heuristics = args.heuristics
  model.Params.IntegralityFocus = 1
  model.Params.NumericFocus = 2
  tolerance = max(1e-9, min(1e-7, args.positive_margin_stop / 10.0))
  model.Params.FeasibilityTol = tolerance
  model.Params.OptimalityTol = tolerance
  model.Params.IntFeasTol = tolerance
  model.Params.Symmetry = 2
  model.Params.Seed = args.seed
  model.Params.Threads = args.threads
  model.Params.TimeLimit = args.timeout
  model.Params.NodefileStart = args.nodefile_start_gb
  model.Params.SoftMemLimit = args.soft_memory_limit_gb
  if args.required_margin is None:
    model.Params.BestObjStop = args.positive_margin_stop
  if args.node_limit is not None:
    model.Params.NodeLimit = args.node_limit

  optimize_margin = args.required_margin is None
  continuous = model.addMVar(
    feature_count + int(optimize_margin),
    lb=(
      np.concatenate((np.full(feature_count, -1.0), (0.0,)))
      if optimize_margin else np.full(feature_count, -1.0)
    ),
    ub=(
      np.concatenate((np.full(feature_count, 1.0), (2.0,)))
      if optimize_margin else np.full(feature_count, 1.0)
    ),
    name="continuous",
  )
  selectors = model.addMVar(
    len(valid_rows), vtype=gp.GRB.BINARY, name="representative"
  )
  if args.witness_source is not None:
    source = json.loads(args.witness_source.read_text(encoding="utf-8"))
    identity = (
      int(source.get("first_minimum", 0)),
      int(source["first_maximum"]),
      int(source.get("first_step", 1)),
      int(source.get("second_minimum", 0)),
      int(source["second_maximum"]),
      int(source.get("second_step", 1)),
      tuple(map(int, source["first_basis"])),
      tuple(map(int, source["second_basis"])),
      tuple(map(int, source["output_basis"])),
      str(source.get("output_code_policy", "any")),
    )
    expected_identity = (
      args.first_minimum, problem.first_maximum, args.first_step,
      args.second_minimum, problem.second_maximum, args.second_step,
      problem.first_basis, problem.second_basis, problem.output_basis,
      args.output_code_policy,
    )
    if identity != expected_identity or int(source.get("auxiliary_bits", 0)):
      raise ValueError("witness source is incompatible with the direct model")
    source_coefficients = tuple(map(float, source.get("coefficients", ())))
    spin_hint = boolean_to_normalized_spin(source_coefficients, problem.n)
    continuous[:feature_count].Start = np.asarray(spin_hint)
    continuous[:feature_count].VarHintVal = np.asarray(spin_hint)
    preferred = {
      tuple(map(int, witness["semantic"])):
        tuple(map(int, witness["original"]))
      for witness in source.get("zero_witnesses", ())
    }
    selector_hint = np.zeros(len(valid_rows))
    offset = 0
    for semantic in group_names:
      representatives = semantic_groups[semantic]
      chosen = preferred.get(semantic)
      if chosen not in representatives:
        chosen = min(
          representatives,
          key=lambda original: qubo_energy(
            source_coefficients, original, ()
          ),
        )
      selector_hint[offset + representatives.index(chosen)] = 1.0
      offset += len(representatives)
    selectors.Start = selector_hint
    selectors.VarHintVal = selector_hint
  invalid = (~valid).astype(np.int8)
  global_matrix = (
    bmat([[
      csr_array(features),
      csr_array(-invalid.reshape(-1, 1)),
    ]], format="csr")
    if optimize_margin else csr_array(features)
  )
  global_rhs = (
    np.full(row_count, -1.0)
    if optimize_margin
    else np.full(row_count, -1.0) + invalid * args.required_margin
  )
  model.addMConstr(
    global_matrix,
    continuous,
    gp.GRB.GREATER_EQUAL,
    global_rhs,
    name="global_nonnegative_and_margin",
  )
  model.addMConstr(
    group_matrix,
    selectors,
    gp.GRB.EQUAL,
    np.ones(len(group_names)),
    name="one_representative_per_semantic",
  )
  valid_features = csr_array(features[valid_rows_array])
  coupling_variables = [continuous[index].item() for index in range(feature_count)]
  for option in range(len(valid_rows)):
    start, end = valid_features.indptr[option:option + 2]
    expression = gp.LinExpr(
      valid_features.data[start:end].tolist(),
      [coupling_variables[int(column)]
       for column in valid_features.indices[start:end]],
    )
    model.addGenConstrIndicator(
      selectors[option].item(),
      True,
      expression,
      gp.GRB.EQUAL,
      -1.0,
      name=f"selected_zero_{option}",
    )
  if optimize_margin:
    model.setObjective(continuous[feature_count], gp.GRB.MAXIMIZE)
  else:
    model.setObjective(0.0)
  model.optimize()

  status_names = {
    gp.GRB.OPTIMAL: "optimal",
    gp.GRB.TIME_LIMIT: "timeout",
    gp.GRB.INFEASIBLE: "unsat",
    gp.GRB.INF_OR_UNBD: "infeasible_or_unbounded",
    gp.GRB.MEM_LIMIT: "memory_limit",
    gp.GRB.NODE_LIMIT: "node_limit",
    gp.GRB.USER_OBJ_LIMIT: "positive_margin_found",
    gp.GRB.INTERRUPTED: "interrupted",
  }
  status = status_names.get(model.Status, f"gurobi_{model.Status}")
  if model.Status == gp.GRB.INFEASIBLE and args.required_margin is not None:
    status = "unsat_at_required_margin"
  margin = None
  coefficients: tuple[int, ...] = ()
  witnesses = []
  selected_witnesses = []
  verified = False
  verification_message = "no positive-margin incumbent"
  if model.SolCount:
    margin = (
      float(continuous[feature_count].X)
      if optimize_margin else float(args.required_margin)
    )
  if (
      model.Status == gp.GRB.OPTIMAL
      and (margin is None or margin <= 1e-10)
  ):
    status = "unsat"
  elif model.Status == gp.GRB.OPTIMAL:
    status = "positive_unverified"
  if (
      model.Status == gp.GRB.NODE_LIMIT
      and float(model.ObjBound) <= 1e-10
  ):
    status = "root_pruned"
  elif model.Status == gp.GRB.NODE_LIMIT:
    status = "root_survivor"
  if margin is not None and margin > 1e-10:
    # The selector columns are ordered by group, hence each CSR row stores the
    # original option indices in its column-index array.
    selected_rows = tuple(
      valid_rows[int(group_matrix.indices[
        max(
          range(group_matrix.indptr[group], group_matrix.indptr[group + 1]),
          key=lambda position: selectors[
            int(group_matrix.indices[position])
          ].X,
        )
      ])]
      for group in range(len(group_names))
    )
    selected_witnesses = [
      {
        "semantic": list(semantic),
        "original": bits[row].astype(int).tolist(),
        "auxiliary": [],
      }
      for semantic, row in zip(group_names, selected_rows)
    ]
    codebook = CodebookCegar(problem, auxiliary_bits=0, seed=args.seed)
    primal = codebook.primal(selected_rows)
    if primal.status != 0:
      verification_message = (
        "positive-margin numerical codebook failed exact recovery: "
        + primal.message
      )
      status = "numerical_candidate"
    else:
      coefficients = _integerize(primal.x)
      verified, verification_message, closure = codebook.verify_active_qubo(
        coefficients
      )
      if verified:
        witnesses = [
          {
            "semantic": list(semantic),
            "original": list(original),
            "auxiliary": list(auxiliary),
          }
          for semantic, (original, auxiliary) in sorted(closure.items())
        ]
        status = "sat"
      else:
        coefficients = ()
        status = "numerical_candidate"

  payload = {
    "relation": (
      "band-radix-multiplication" if banded else "radix-multiplication"
    ),
    "search": "losslessly-normalized-joint-gurobi-milp",
    "first_minimum": args.first_minimum,
    "first_maximum": args.first_maximum,
    "first_step": args.first_step,
    "second_minimum": args.second_minimum,
    "second_maximum": args.second_maximum,
    "second_step": args.second_step,
    "first_basis": list(args.first_basis),
    "second_basis": list(args.second_basis),
    "output_basis": list(args.output_basis),
    "output_code_policy": args.output_code_policy,
    "auxiliary_bits": 0,
    "visible_variables": problem.n,
    "total_variables": problem.n,
    "semantic_groups": len(group_names),
    "valid_representatives": len(valid_rows),
    "global_rows": row_count,
    "spin_features": feature_count,
    "status": status,
    "normalized_margin": margin,
    "required_margin": args.required_margin,
    "best_bound": float(model.ObjBound),
    "mip_gap": float(model.MIPGap) if model.SolCount else None,
    "nodes": float(model.NodeCount),
    "runtime": float(model.Runtime),
    "coefficients": list(coefficients),
    "zero_witnesses": witnesses,
    "selected_witnesses": selected_witnesses,
    "closure_pairs": [witness["semantic"][:2] for witness in witnesses],
    "closure_size": len(witnesses),
    "complete_semantics": verified,
    "verification": verification_message,
  }
  save(args.checkpoint, payload)
  model.dispose()
  print(json.dumps(payload), flush=True)


if __name__ == "__main__":
  main()
