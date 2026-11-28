#!/usr/bin/env python3
"""Cheap LP-first fixed-chart probe for an explicit modular radix family.

This is deliberately not a global existential-feasibility test.  It chooses
several deterministic representatives in every semantic fiber, rejects a
chart first by a continuous bounded LP, and invokes the integer separator only
for LP survivors.  Every SAT result is exhaustively verified.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  verify_existential_modular_multiplication_qubo,
)
from scripts.search_alternating_full_modular_qubo import (
  flat_to_modular_coefficients,
  truth_table,
)
from scripts.search_fixed_radix_transversal_benders import (
  solve_separator_oracle,
)


def subset_residues(weights, modulus: int) -> set[int]:
  values = {0}
  for weight in weights:
    values |= {(value + int(weight)) % modulus for value in tuple(values)}
  return values


def chart_scores(bits: np.ndarray, seed: int):
  """Named deterministic row scores; lower is selected within each fiber."""
  width = bits.shape[1]
  row = np.arange(len(bits), dtype=np.int64)
  hamming = bits.sum(axis=1, dtype=np.int64)
  yield "minimum_hamming", hamming
  yield "maximum_hamming", -hamming
  yield "lexicographic", row
  yield "reverse_lexicographic", -row
  # Signed coordinate orders test nonlocal charts without any MILP selectors.
  for index in range(8):
    rng = np.random.default_rng(seed + index)
    weights = rng.integers(-4 * width, 4 * width + 1, size=width)
    weights[weights == 0] = 1
    yield f"signed_linear_{index}", bits @ weights


def selected_rows(groups, scores: np.ndarray) -> tuple[int, ...]:
  return tuple(
    int(group[int(np.argmin(scores[group]))]) for group in groups
  )


def continuous_chart_lp(
    features, valid_rows, selected, *, bound: int, timeout: float,
    threads: int, seed: int,
):
  import gurobipy as gp
  from gurobipy import GRB

  valid_mask = np.zeros(len(features), dtype=bool)
  valid_mask[valid_rows] = True
  invalid_rows = np.flatnonzero(~valid_mask)
  model = gp.Model("fixed_chart_continuous_separator")
  model.Params.OutputFlag = 0
  model.Params.Presolve = 2
  model.Params.Threads = threads
  model.Params.Seed = seed
  model.Params.TimeLimit = timeout
  q = model.addMVar(
    features.shape[1], lb=-bound, ub=bound,
    vtype=GRB.CONTINUOUS, name="q",
  )
  model.addMConstr(
    features[valid_rows], q, GRB.GREATER_EQUAL,
    np.zeros(len(valid_rows), dtype=np.float64),
  )
  model.addMConstr(
    features[invalid_rows], q, GRB.GREATER_EQUAL,
    np.ones(len(invalid_rows), dtype=np.float64),
  )
  model.addMConstr(
    features[np.asarray(selected, dtype=np.int64)], q, GRB.EQUAL,
    np.zeros(len(selected), dtype=np.float64),
  )
  model.setObjective(0.0, GRB.MINIMIZE)
  started = time.monotonic()
  try:
    model.optimize()
    if model.Status == GRB.INFEASIBLE:
      status = "lp_infeasible"
    elif model.SolCount:
      status = "lp_survivor"
    else:
      status = "lp_timeout"
    return {
      "status": status,
      "seconds": time.monotonic() - started,
      "solver_status": int(model.Status),
    }
  finally:
    model.dispose()


def atomic_json(path: Path, payload) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--basis-file", type=Path, required=True)
  parser.add_argument("--coefficient-bound", type=int, default=2)
  parser.add_argument("--lp-timeout", type=float, default=2.0)
  parser.add_argument("--integer-timeout", type=float, default=5.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=20260814)
  parser.add_argument("--diagonal-only", action="store_true")
  parser.add_argument("--shards", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if args.shards <= 0 or not 0 <= args.shard_index < args.shards:
    parser.error("invalid shard selection")

  bases = tuple(dict.fromkeys(
    tuple(map(int, basis))
    for basis in json.loads(args.basis_file.read_text(encoding="utf-8"))
  ))
  if not bases or len({len(basis) for basis in bases}) != 1:
    raise ValueError("basis file must contain one nonempty uniform-width family")
  required = {
    residue for residue in range(args.modulus)
    if math.gcd(residue, args.modulus) == 1
  }
  for basis in bases:
    missing = required - subset_residues(basis, args.modulus)
    if missing:
      raise ValueError(f"basis {basis} misses units {sorted(missing)}")

  records = []
  certificate = None
  started = time.monotonic()
  pair_index = 0
  for left_index, left in enumerate(bases):
    right_indices = (
      (left_index,) if args.diagonal_only
      else range(left_index, len(bases))
    )
    for right_index in right_indices:
      if pair_index % args.shards != args.shard_index:
        pair_index += 1
        continue
      right = bases[right_index]
      problem = ExistentialModularMultiplicationProblem(
        args.modulus, 1, left, right, _coverage_proved=True,
      )
      bits, features, margins, _semantics, groups = truth_table(problem)
      valid_rows = np.flatnonzero(margins == 0)
      for chart_index, (name, scores) in enumerate(
          chart_scores(bits, args.seed + 1009 * pair_index)
      ):
        selected = selected_rows(groups, scores)
        lp = continuous_chart_lp(
          features, valid_rows, selected,
          bound=args.coefficient_bound, timeout=args.lp_timeout,
          threads=args.threads,
          seed=args.seed + 1009 * pair_index + chart_index,
        )
        record = {
          "pair_index": pair_index,
          "left_index": left_index, "right_index": right_index,
          "left_basis": list(left), "right_basis": list(right),
          "chart": name, "selected_rows": list(selected), **lp,
        }
        if lp["status"] == "lp_survivor":
          exact = solve_separator_oracle(
            features, valid_rows, groups, selected,
            coefficient_bound=args.coefficient_bound,
            timeout=args.integer_timeout, threads=args.threads,
            seed=args.seed + 2003 * pair_index + chart_index,
          )
          record["integer_status"] = exact["status"]
          record["integer_seconds"] = exact["elapsed_seconds"]
          if exact["status"] == "sat":
            coefficients = flat_to_modular_coefficients(
              exact["coefficients"], problem.n, 0,
            )
            verified, message, witnesses = (
              verify_existential_modular_multiplication_qubo(
                problem, coefficients, 0,
              )
            )
            if not verified:
              raise AssertionError(message)
            certificate = {
              "format": "cryptoqubo.fixed-chart-combined-radix.v1",
              "status": "sat", "method": "combined-radix-fixed-chart",
              "modulus": args.modulus, "target": 1,
              "left_basis": list(left), "right_basis": list(right),
              "auxiliary_bits": 0, "chart": name,
              "selected_rows": list(selected),
              "coefficients": list(coefficients),
              "zero_witnesses": witnesses,
              "max_abs_coefficient": max(map(abs, coefficients)),
            }
        records.append(record)
        atomic_json(args.output, {
          "status": "sat" if certificate else "running",
          "modulus": args.modulus, "coefficient_bound": args.coefficient_bound,
          "basis_count": len(bases), "records": records,
          "diagonal_only": args.diagonal_only,
          "shards": args.shards, "shard_index": args.shard_index,
          "certificate": certificate,
          "elapsed_seconds": time.monotonic() - started,
        })
        if certificate is not None:
          print(json.dumps(certificate, indent=2))
          return
      pair_index += 1
  atomic_json(args.output, {
    "status": "no_fixed_chart_sat", "global_status": "unknown",
    "modulus": args.modulus, "coefficient_bound": args.coefficient_bound,
    "basis_count": len(bases), "records": records,
    "diagonal_only": args.diagonal_only,
    "shards": args.shards, "shard_index": args.shard_index,
    "certificate": None, "elapsed_seconds": time.monotonic() - started,
  })
  print(json.dumps({
    "status": "no_fixed_chart_sat", "global_status": "unknown",
    "records": len(records), "elapsed_seconds": time.monotonic() - started,
  }, indent=2))


if __name__ == "__main__":
  main()
