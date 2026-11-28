#!/usr/bin/env python3
"""Globally polish a legacy certificate while leaving fiber choices free."""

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

from scripts.scan_modular_basis_pair_catalog import (
  polish_coefficients,
  qubo_features,
  relation_rows,
  verify,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("input", type=Path)
  parser.add_argument("--timeout", type=float, default=120.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--max-only", action="store_true")
  parser.add_argument(
    "--coefficient-bound", type=int,
    help="solve directly inside this coefficient box instead of the source box",
  )
  parser.add_argument(
    "--target-max", type=int,
    help="stop the max-coefficient stage once this value is reached",
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  source = json.loads(args.input.read_text(encoding="utf-8"))
  left = tuple(map(int, source["left_basis"]))
  right = tuple(map(int, source["right_basis"]))
  coefficients = tuple(map(int, source["coefficients"]))
  coefficient_bound = (
    args.coefficient_bound
    if args.coefficient_bound is not None
    else max(map(abs, coefficients))
  )
  variable_count = len(left) + len(right)
  words = np.arange(1 << variable_count, dtype=np.uint64)
  shifts = np.arange(variable_count, dtype=np.uint64)
  bits = ((words[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  features = qubo_features(bits)
  valid_rows, groups = relation_rows(
    int(source["modulus"]), left, right, "product",
    int(source["target"]), bits,
  )
  if not verify(features, valid_rows, groups, list(coefficients)):
    raise ValueError("source coefficient ordering does not verify")

  import gurobipy as gp
  env = gp.Env(empty=True)
  env.setParam("OutputFlag", 0)
  env.start()
  started = time.monotonic()
  try:
    result, metadata = polish_coefficients(
      env, features, valid_rows, groups, list(coefficients),
      coefficient_bound, args.timeout, 20260812,
      threads=args.threads,
      max_only=args.max_only,
      stop_at=args.target_max,
    )
  finally:
    env.dispose()
  if not verify(features, valid_rows, groups, result):
    raise AssertionError("global polish returned an invalid certificate")
  payload = {
    **source,
    "method": "legacy-one-shot-plus-global-free-fiber-polish",
    "original_max_abs_coefficient": max(map(abs, coefficients)),
    "coefficient_bound": coefficient_bound,
    "max_abs_coefficient": max(map(abs, result)),
    "nonzero": sum(value != 0 for value in result),
    "l1": sum(map(abs, result)),
    "coefficients": result,
    "global_polish": metadata,
    "max_only": args.max_only,
    "target_max": args.target_max,
    "elapsed_seconds": time.monotonic() - started,
    "verified": True,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
