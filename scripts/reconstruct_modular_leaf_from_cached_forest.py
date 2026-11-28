#!/usr/bin/env python3
"""Refit a cached modular leaf from its radix and zero forest in one MILP."""

from __future__ import annotations

import argparse
import json
from math import gcd
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_p23_compact_maxq2_radices import (
  make_features,
  solve_fixed_forest,
)


def atomic_json(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def verify(entry: dict, coefficients: list[int]) -> bool:
  modulus = int(entry["modulus"])
  target = int(entry.get("target", 1))
  left = tuple(map(int, entry["left_basis"]))
  right = tuple(map(int, entry["right_basis"]))
  auxiliary_count = len(entry.get("auxiliary_one_sets", ()))
  width = len(left) + len(right) + auxiliary_count
  bits, features = make_features(width)
  energies = features @ np.asarray(coefficients, dtype=np.int64)
  if np.any(energies < 0):
    return False
  left_values = bits[:, :len(left)] @ np.asarray(left, dtype=np.int64)
  right_values = (
    bits[:, len(left):len(left) + len(right)]
    @ np.asarray(right, dtype=np.int64)
  )
  valid = (left_values * right_values - target) % modulus == 0
  if np.any(energies[~valid] < 1):
    return False
  covered = set()
  for row in np.flatnonzero(energies == 0):
    if not valid[row]:
      return False
    lvalue = int(left_values[row] % modulus)
    rvalue = int(right_values[row] % modulus)
    if gcd(lvalue, modulus) == 1 and gcd(rvalue, modulus) == 1:
      covered.add((lvalue, rvalue))
  expected = {
    (value, target * pow(value, -1, modulus) % modulus)
    for value in range(modulus) if gcd(value, modulus) == 1
  }
  return expected <= covered


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("catalog", type=Path)
  parser.add_argument("--modulus", type=int, required=True)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--coefficient-bound", type=int, required=True)
  parser.add_argument("--timeout", type=float, default=120.0)
  parser.add_argument("--seed", type=int, default=20260817)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  catalog = json.loads(args.catalog.read_text(encoding="utf-8"))
  entry = next(
    row for row in catalog["entries"]
    if int(row["modulus"]) == args.modulus
    and int(row.get("target", 1)) == args.target
  )
  left = tuple(map(int, entry["left_basis"]))
  right = tuple(map(int, entry["right_basis"]))
  auxiliary_sets = tuple(
    {tuple(map(int, pair)) for pair in one_set}
    for one_set in entry.get("auxiliary_one_sets", ())
  )
  width = len(left) + len(right) + len(auxiliary_sets)
  bits, features = make_features(width)
  left_values = bits[:, :len(left)] @ np.asarray(left, dtype=np.int64)
  right_values = (
    bits[:, len(left):len(left) + len(right)]
    @ np.asarray(right, dtype=np.int64)
  )
  semantic_valid = (
    (left_values * right_values - args.target) % args.modulus == 0
  )
  valid_rows = np.flatnonzero(semantic_valid)
  representatives = []
  for left_word, right_word, _output in entry["zero_minterms"]:
    auxiliary_word = 0
    for index, one_set in enumerate(auxiliary_sets):
      if (int(left_word), int(right_word)) in one_set:
        auxiliary_word |= 1 << index
    representatives.append(
      int(left_word)
      | (int(right_word) << len(left))
      | (auxiliary_word << (len(left) + len(right)))
    )

  import gurobipy as gp
  env = gp.Env(empty=True)
  env.setParam("OutputFlag", 0)
  env.setParam("Threads", 1)
  env.start()
  started = time.monotonic()
  try:
    status, coefficients, solver_seconds = solve_fixed_forest(
      env, features, valid_rows, representatives,
      coefficient_bound=args.coefficient_bound,
      timeout=args.timeout, seed=args.seed,
    )
  finally:
    env.dispose()
  result = {
    "format": "cryptoqubo.cached-forest-one-shot-refit.v1",
    "scope": (
      "coefficient synthesis starts without a coefficient warm start; radix "
      "and zero representative forest are supplied by the cached certificate"
    ),
    "modulus": args.modulus,
    "target": args.target,
    "left_basis": list(left),
    "right_basis": list(right),
    "radix_variables": len(left) + len(right),
    "auxiliary_variables": len(auxiliary_sets),
    "coefficient_bound": args.coefficient_bound,
    "representatives": representatives,
    "status": status,
    "coefficients": coefficients,
    "maximum_absolute_coefficient": (
      max(map(abs, coefficients)) if coefficients is not None else None
    ),
    "verified": (
      verify(entry, coefficients) if coefficients is not None else False
    ),
    "solver_seconds": solver_seconds,
    "elapsed_seconds": time.monotonic() - started,
  }
  atomic_json(args.output, result)
  print(json.dumps({
    key: result[key] for key in (
      "modulus", "status", "verified", "radix_variables",
      "auxiliary_variables", "maximum_absolute_coefficient",
      "solver_seconds",
    )
  }))


if __name__ == "__main__":
  main()
