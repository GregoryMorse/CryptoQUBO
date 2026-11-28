#!/usr/bin/env python3
"""Strictly verify a consecutive band of cached fixed-product leaves."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  verify_existential_modular_multiplication_qubo,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--moduli", type=int, nargs="+", required=True)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  cache = load_modular_cache(args.cache)
  records = []
  for modulus in args.moduli:
    key = (modulus, args.target, False)
    started = time.perf_counter()
    if key not in cache:
      records.append({
        "modulus": modulus,
        "target": args.target,
        "status": "missing",
      })
      continue
    entry = cache[key]
    left_width, right_width = map(int, entry[:2])
    auxiliaries = len(entry[7])
    problem = ExistentialModularMultiplicationProblem(
      modulus, args.target, entry[2], entry[3]
    )
    verified, message, witnesses = verify_existential_modular_multiplication_qubo(
      problem, entry[6], auxiliaries
    )
    records.append({
      "modulus": modulus,
      "target": args.target,
      "status": "verified" if verified else "invalid",
      "message": message,
      "left_basis": list(entry[2]),
      "right_basis": list(entry[3]),
      "original_variables": left_width + right_width,
      "auxiliary_variables": auxiliaries,
      "maximum_absolute_coefficient": max(map(abs, entry[6]), default=0),
      "nonzero_coefficients": sum(value != 0 for value in entry[6]),
      "semantic_witnesses": len(witnesses),
      "runtime_seconds": time.perf_counter() - started,
    })
  result = {
    "format": "cryptoqubo.bottom-up-modular-band-verification.v1",
    "cache": str(args.cache),
    "all_verified": all(record["status"] == "verified" for record in records),
    "records": records,
  }
  rendered = json.dumps(result, indent=2)
  print(rendered)
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered + "\n", encoding="utf-8")
  if not result["all_verified"]:
    raise SystemExit(1)


if __name__ == "__main__":
  main()
