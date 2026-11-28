#!/usr/bin/env python3
"""Heuristically find a bounded QUBO by maximizing covered semantic fibers.

For a fixed pair of modular radices, this model keeps the exact global
energy inequalities but relaxes the requirement that every inverse fiber
contains a zero into an objective.  A score equal to ``phi(n)`` is therefore
an exact existential QUBO certificate; lower scores are search diagnostics,
not infeasibility results.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.scan_modular_basis_pair_catalog import relation_rows, verify
from scripts.search_p23_compact_maxq2_radices import make_features


def parse_basis(text: str) -> tuple[int, ...]:
  values = tuple(int(value) for value in text.split(",") if value)
  if not values:
    raise argparse.ArgumentTypeError("basis must contain at least one weight")
  return values


def atomic_json(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def feature_keys(width: int) -> tuple[tuple[int, ...], ...]:
  return (
    *((index,) for index in range(width)),
    *((first, second) for first in range(width)
      for second in range(first + 1, width)),
    (),
  )


def lift_warm_coefficients(
    payload: dict,
    left: tuple[int, ...],
    right: tuple[int, ...],
    coefficient_bound: int,
) -> tuple[int, ...]:
  """Lift a one-coordinate-smaller separator with a positive bit penalty."""
  old_left = tuple(map(int, payload["left_basis"]))
  old_right = tuple(map(int, payload["right_basis"]))
  old_q = tuple(map(int, payload["coefficients"]))
  if left == old_left and right == old_right:
    if len(old_q) != len(feature_keys(len(left) + len(right))):
      raise ValueError("warm-start coefficient vector has the wrong length")
    return old_q
  if left == old_left and right[:-1] == old_right:
    variable_map = tuple(range(len(old_left) + len(old_right)))
    added = len(left) + len(right) - 1
  elif left[:-1] == old_left and right == old_right:
    variable_map = (
      *range(len(old_left)),
      *(len(left) + index for index in range(len(old_right))),
    )
    added = len(old_left)
  else:
    raise ValueError(
      "warm start must be the prefix codebook with exactly one added bit"
    )
  old_keys = feature_keys(len(variable_map))
  if len(old_q) != len(old_keys):
    raise ValueError("warm-start coefficient vector has the wrong length")
  new_keys = feature_keys(len(left) + len(right))
  new_index = {key: index for index, key in enumerate(new_keys)}
  lifted = [0] * len(new_keys)
  for key, value in zip(old_keys, old_q):
    mapped = tuple(variable_map[index] for index in key)
    lifted[new_index[mapped]] = value
  # Rows with the new bit set receive a strictly positive penalty.  Thus a
  # globally valid old separator remains globally valid, while preserving all
  # of its semantic zeros in the new-bit-zero slice.
  lifted[new_index[(added,)]] = coefficient_bound
  return tuple(lifted)


def solve(
    modulus: int,
    left: tuple[int, ...],
    right: tuple[int, ...],
    *,
    coefficient_bound: int,
    timeout: float,
    seed: int,
    threads: int,
    constant: int | None,
    warm_start: Path | None,
    output: Path,
) -> dict:
  import gurobipy as gp
  from gurobipy import GRB

  bits, features = make_features(len(left) + len(right))
  valid_rows, groups = relation_rows(
    modulus, left, right, "product", 1, bits,
  )
  valid_mask = np.zeros(len(features), dtype=bool)
  valid_mask[valid_rows] = True
  invalid_rows = np.flatnonzero(~valid_mask)

  model = gp.Model("fixed_radix_max_coverage")
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.TimeLimit = timeout
  model.Params.Seed = seed
  model.Params.Presolve = 2
  model.Params.MIPFocus = 1
  model.Params.IntegralityFocus = 1
  model.Params.Symmetry = 2
  q = model.addMVar(
    features.shape[1], lb=-coefficient_bound, ub=coefficient_bound,
    vtype=GRB.INTEGER, name="q",
  )
  model.addMConstr(
    features[valid_rows], q, GRB.GREATER_EQUAL,
    np.zeros(len(valid_rows), dtype=np.float64), name="valid_nonnegative",
  )
  model.addMConstr(
    features[invalid_rows], q, GRB.GREATER_EQUAL,
    np.ones(len(invalid_rows), dtype=np.float64), name="invalid_gap",
  )
  if constant is not None:
    model.addConstr(q[-1] == constant, name="fixed_constant")

  covered = []
  zero_indicators = []
  group_zero_indicators = []
  for group_index, raw_group in enumerate(groups):
    rows = np.asarray(raw_group, dtype=int)
    row_zero = model.addMVar(
      len(rows), vtype=GRB.BINARY, name=f"zero_{group_index}",
    )
    # Every row energy is at most B times its number of active features.
    big_m = (
      coefficient_bound * np.count_nonzero(features[rows], axis=1)
    ).astype(np.float64)
    model.addConstr(
      features[rows] @ q + big_m * row_zero <= big_m,
      name=f"zero_implication_{group_index}",
    )
    group_covered = model.addVar(
      vtype=GRB.BINARY, name=f"covered_{group_index}",
    )
    model.addConstr(
      group_covered <= row_zero.sum(), name=f"cover_{group_index}",
    )
    covered.append(group_covered)
    zero_indicators.extend(row_zero.tolist())
    group_zero_indicators.append((rows, row_zero, group_covered))

  if warm_start is not None:
    warm_payload = json.loads(warm_start.read_text(encoding="utf-8"))
    lifted = lift_warm_coefficients(
      warm_payload, left, right, coefficient_bound,
    )
    q.Start = np.asarray(lifted, dtype=np.float64)
    warm_energies = features @ np.asarray(lifted, dtype=np.int64)
    for rows, row_zero, group_covered in group_zero_indicators:
      zeros = warm_energies[rows] == 0
      row_zero.Start = zeros.astype(np.float64)
      group_covered.Start = float(np.any(zeros))

  covered = tuple(covered)
  score = gp.quicksum(covered)
  model.setObjective(score, GRB.MAXIMIZE)
  started = time.monotonic()
  best_payload: dict | None = None

  def checkpoint_callback(cb_model, where):
    nonlocal best_payload
    if where != GRB.Callback.MIPSOL:
      return
    score_value = int(round(sum(cb_model.cbGetSolution(list(covered)))))
    if best_payload is not None and score_value <= best_payload["covered_fibers"]:
      return
    candidate = tuple(
      int(round(value)) for value in cb_model.cbGetSolution(q).tolist()
    )
    certified = score_value == len(groups) and verify(
      features, valid_rows, groups, candidate,
    )
    best_payload = {
      "status": "sat" if certified else "partial",
      "modulus": modulus,
      "target": 1,
      "left_basis": list(left),
      "right_basis": list(right),
      "variables": len(left) + len(right),
      "auxiliary_variables": 0,
      "coefficient_bound": coefficient_bound,
      "covered_fibers": score_value,
      "total_fibers": len(groups),
      "missing_fibers": len(groups) - score_value,
      "coefficients": list(candidate),
      "verified": bool(certified),
      "elapsed_seconds": time.monotonic() - started,
      "seed": seed,
      "constant": constant,
      "warm_start": str(warm_start) if warm_start is not None else None,
    }
    atomic_json(output, best_payload)
    print(
      f"covered={score_value}/{len(groups)} "
      f"verified={certified} elapsed={best_payload['elapsed_seconds']:.3f}",
      flush=True,
    )
    if certified:
      cb_model.terminate()

  model.optimize(checkpoint_callback)
  status_names = {
    GRB.OPTIMAL: "optimal",
    GRB.TIME_LIMIT: "timeout",
    GRB.INFEASIBLE: "base_infeasible",
    GRB.INTERRUPTED: "interrupted",
    GRB.MEM_LIMIT: "memory_limit",
  }
  solver_status = status_names.get(model.Status, f"gurobi_{model.Status}")
  if best_payload is None:
    best_payload = {
      "status": solver_status,
      "modulus": modulus,
      "target": 1,
      "left_basis": list(left),
      "right_basis": list(right),
      "variables": len(left) + len(right),
      "auxiliary_variables": 0,
      "coefficient_bound": coefficient_bound,
      "covered_fibers": 0,
      "total_fibers": len(groups),
      "missing_fibers": len(groups),
      "coefficients": None,
      "verified": False,
      "elapsed_seconds": time.monotonic() - started,
      "seed": seed,
      "constant": constant,
      "warm_start": str(warm_start) if warm_start is not None else None,
    }
  best_payload["solver_status"] = solver_status
  best_payload["solver_bound"] = (
    float(model.ObjBound) if model.SolCount else None
  )
  best_payload["node_count"] = float(model.NodeCount)
  best_payload["elapsed_seconds"] = time.monotonic() - started
  atomic_json(output, best_payload)
  model.dispose()
  return best_payload


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--left-basis", type=parse_basis, required=True)
  parser.add_argument("--right-basis", type=parse_basis, required=True)
  parser.add_argument("--coefficient-bound", type=int, default=2)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=20260812)
  parser.add_argument("--constant", type=int, choices=(1, 2))
  parser.add_argument("--warm-start", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = solve(
    args.modulus, args.left_basis, args.right_basis,
    coefficient_bound=args.coefficient_bound,
    timeout=args.timeout, seed=args.seed, threads=args.threads,
    constant=args.constant, warm_start=args.warm_start, output=args.output,
  )
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
