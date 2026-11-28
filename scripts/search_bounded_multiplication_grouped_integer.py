#!/usr/bin/env python3
"""Bounded-integer QUBO search for target-uniform band multiplication.

Every raw valid row is constrained to have nonnegative integer energy and
every invalid row has energy at least one.  If a semantic multiplication
fiber has ``m`` raw representatives, the additional inequality

    sum(energy(row) for row in fiber) <= m - 1

forces at least one representative to have energy zero.  This is a useful
selector-free sufficient formulation, not an equivalence: a valid QUBO may
assign large positive energy to the nonselected aliases and violate the sum
inequality.  Consequently an infeasible result here is only a screen, never a
lower bound for ideal-QUBO feasibility.  Returned successes are exhaustively
rechecked.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import numpy as np

from sat_qubo.multiplication_qubo import (
  ExistentialBandRadixMultiplicationProblem,
)
from scripts.scan_modular_square_bases import parse_basis


def features(bits: np.ndarray) -> np.ndarray:
  """Return Boolean constant/linear/quadratic features in QUBO order."""
  bits = np.asarray(bits, dtype=np.int8)
  rows, variables = bits.shape
  result = np.empty(
    (rows, variables + variables * (variables - 1) // 2 + 1),
    dtype=np.int8,
  )
  result[:, :variables] = bits
  position = variables
  for first in range(variables):
    for second in range(first + 1, variables):
      result[:, position] = bits[:, first] * bits[:, second]
      position += 1
  result[:, position] = 1
  return result


def save(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--first-minimum", type=int, required=True)
  parser.add_argument("--first-maximum", type=int, required=True)
  parser.add_argument("--first-step", type=int, required=True)
  parser.add_argument("--second-minimum", type=int, required=True)
  parser.add_argument("--second-maximum", type=int, required=True)
  parser.add_argument("--second-step", type=int, required=True)
  parser.add_argument("--first-basis", type=parse_basis, required=True)
  parser.add_argument("--second-basis", type=parse_basis, required=True)
  parser.add_argument("--output-basis", type=parse_basis, required=True)
  parser.add_argument("--coefficient-bound", type=int, required=True)
  parser.add_argument(
    "--fixed-codebook-source",
    type=Path,
    help=(
      "certificate whose selected witnesses are fixed to zero; this is an "
      "exact coefficient-feasibility test for that codebook"
    ),
  )
  parser.add_argument("--timeout", type=float, default=1800)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=16)
  parser.add_argument("--nodefile-start-gb", type=float, default=2)
  parser.add_argument("--seed", type=int, default=83001)
  parser.add_argument("--verbose", action="store_true")
  parser.add_argument("--checkpoint", type=Path, required=True)
  args = parser.parse_args()
  if (
      args.coefficient_bound < 1
      or args.timeout <= 0
      or args.threads < 1
  ):
    parser.error("bound, timeout, and threads must be positive")

  try:
    import gurobipy as gp
  except ImportError as error:
    raise RuntimeError("gurobipy is required") from error

  problem = ExistentialBandRadixMultiplicationProblem(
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
  row_count = 1 << problem.n
  words = np.arange(row_count, dtype=np.uint64)
  shifts = np.arange(problem.n, dtype=np.uint64)
  bits = ((words[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  feature_matrix = features(bits)
  valid = np.asarray([problem.is_valid(row) for row in bits], dtype=bool)
  thresholds = (~valid).astype(np.int8)
  row_for_original = {
    tuple(map(int, row)): index for index, row in enumerate(bits)
  }
  groups = problem.semantic_groups()

  model = gp.Model("grouped_integer_band_multiplication")
  model.Params.OutputFlag = int(args.verbose)
  model.Params.IntegralityFocus = 1
  model.Params.MIPFocus = 1
  model.Params.NumericFocus = 2
  model.Params.Symmetry = 2
  model.Params.Seed = args.seed
  model.Params.Threads = args.threads
  model.Params.TimeLimit = args.timeout
  model.Params.SoftMemLimit = args.soft_memory_limit_gb
  model.Params.NodefileStart = args.nodefile_start_gb
  coefficients = model.addMVar(
    feature_matrix.shape[1],
    lb=-args.coefficient_bound,
    ub=args.coefficient_bound,
    vtype=gp.GRB.INTEGER,
    name="coefficient",
  )
  model.addMConstr(
    feature_matrix,
    coefficients,
    gp.GRB.GREATER_EQUAL,
    thresholds,
    name="global_separation",
  )
  fixed_rows = None
  fixed_codebook = None
  if args.fixed_codebook_source is not None:
    source = json.loads(
      args.fixed_codebook_source.read_text(encoding="utf-8")
    )
    source_witnesses = (
      source.get("selected_witnesses") or source.get("zero_witnesses")
    )
    codebook = {
      tuple(map(int, witness["semantic"])):
        tuple(map(int, witness["original"]))
      for witness in source_witnesses
    }
    if set(codebook) != set(groups):
      raise ValueError("fixed codebook source does not cover this relation")
    if any(codebook[semantic] not in groups[semantic] for semantic in groups):
      raise ValueError("fixed codebook source contains an invalid witness")
    fixed_codebook = codebook
    fixed_rows = np.asarray([
      row_for_original[codebook[semantic]] for semantic in sorted(groups)
    ], dtype=int)
    model.addMConstr(
      feature_matrix[fixed_rows], coefficients, gp.GRB.EQUAL,
      np.zeros(len(fixed_rows)), name="fixed_codebook_zero",
    )
  else:
    for index, semantic in enumerate(sorted(groups)):
      rows = np.asarray([
        row_for_original[tuple(map(int, original))]
        for original in groups[semantic]
      ], dtype=int)
      summed_features = np.asarray(
        feature_matrix[rows].sum(axis=0)
      ).reshape(-1)
      model.addConstr(
        summed_features @ coefficients <= len(rows) - 1,
        name=f"fiber_contains_zero_{index}",
      )
  model.setObjective(0.0)
  model.optimize()

  status_names = {
    gp.GRB.OPTIMAL: "sat",
    gp.GRB.INFEASIBLE: (
      "fixed_codebook_unsat_within_bound"
      if fixed_rows is not None else "grouped_screen_infeasible"
    ),
    gp.GRB.TIME_LIMIT: "timeout",
    gp.GRB.MEM_LIMIT: "memory_limit",
    gp.GRB.INTERRUPTED: "interrupted",
  }
  status = status_names.get(model.Status, f"gurobi_{model.Status}")
  result: tuple[int, ...] = ()
  witnesses = []
  verified = False
  verification = "no incumbent"
  if model.SolCount:
    result = tuple(int(round(value)) for value in coefficients.X.tolist())
    energies = feature_matrix @ np.asarray(result, dtype=np.int64)
    global_ok = bool(np.all(energies >= thresholds))
    complete = True
    for semantic in sorted(groups):
      candidates = tuple(
        row_for_original[tuple(map(int, original))]
        for original in groups[semantic]
      )
      row = min(candidates, key=lambda item: (int(energies[item]), item))
      if energies[row] != 0:
        complete = False
        break
      witnesses.append({
        "semantic": list(semantic),
        "original": bits[row].astype(int).tolist(),
        "auxiliary": [],
      })
    verified = global_ok and complete
    verification = (
      "exhaustive integer cube and every semantic fiber verified"
      if verified else "incumbent failed exhaustive verification"
    )
    status = "sat" if verified else "numerical_failure"

  payload = {
    "relation": "band-radix-multiplication",
    "search": "grouped-integer-gurobi-no-selector",
    "fixed_codebook_source": (
      str(args.fixed_codebook_source)
      if args.fixed_codebook_source is not None else None
    ),
    "first_minimum": args.first_minimum,
    "first_maximum": args.first_maximum,
    "first_step": args.first_step,
    "second_minimum": args.second_minimum,
    "second_maximum": args.second_maximum,
    "second_step": args.second_step,
    "first_basis": list(args.first_basis),
    "second_basis": list(args.second_basis),
    "output_basis": list(args.output_basis),
    "coefficient_bound": args.coefficient_bound,
    "visible_variables": problem.n,
    "post_fix_variables": len(args.first_basis) + len(args.second_basis),
    "semantic_groups": len(groups),
    "global_rows": row_count,
    "status": status,
    "runtime": float(model.Runtime),
    "nodes": float(model.NodeCount),
    "coefficients": list(result),
    "maximum_absolute_coefficient": (
      max(map(abs, result), default=0) if result else None
    ),
    "nonzero_coefficients": (
      sum(value != 0 for value in result) if result else None
    ),
    "zero_witnesses": witnesses,
    "selected_witnesses": (
      [
        {
          "semantic": list(semantic),
          "original": list(fixed_codebook[semantic]),
          "auxiliary": [],
        }
        for semantic in sorted(fixed_codebook)
      ]
      if fixed_codebook is not None else []
    ),
    "complete_semantics": verified,
    "verification": verification,
  }
  save(args.checkpoint, payload)
  model.dispose()
  print(json.dumps(payload), flush=True)


if __name__ == "__main__":
  main()
