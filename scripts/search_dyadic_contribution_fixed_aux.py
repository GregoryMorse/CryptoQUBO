#!/usr/bin/env python3
"""Test one local Boolean companion for the r=10 contribution decoder."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import (  # noqa: E402
  synthesize_fixed_witness_qubo, verify_fixed_witness_qubo,
)
from scripts.search_dyadic_contribution_codebook import _target  # noqa: E402


def run(indices: tuple[int, ...], truth_code: int, timeout: float,
        threads: int) -> dict:
  table, _codes, _seeds, _offset, _inputs, _states = _target()
  if any(not 0 <= index < 9 for index in indices):
    raise ValueError("input indices must lie in 0..8")
  if not 0 <= truth_code < (1 << (1 << len(indices))):
    raise ValueError("truth code is outside the selected local arity")
  column = []
  for original in range(1 << 13):
    input_word = original >> 4
    local = 0
    for index in indices:
      bit = (input_word >> (8 - index)) & 1
      local = (local << 1) | bit
    column.append((truth_code >> local) & 1)
  encoding = synthesize_fixed_witness_qubo(
    table, 13, (tuple(column),), time_limit=timeout,
    maximum_iterations=1000, cut_batch_size=4096,
    eager_constraints=True, threads=threads,
  )
  verified, message = verify_fixed_witness_qubo(table, encoding)
  return {
    "format": "cryptoqubo.dyadic-contribution-fixed-aux.v1",
    "status": encoding.status,
    "verified": verified,
    "indices": list(indices),
    "truth_code": truth_code,
    "total_radix_variables": 23,
    "coefficients": (list(encoding.coefficients)
                     if encoding.coefficients else None),
    "maximum_absolute_coefficient": (
      max(map(abs, encoding.coefficients)) if encoding.coefficients else None
    ),
    "nnz": (sum(value != 0 for value in encoding.coefficients)
            if encoding.coefficients else None),
    "message": message,
    "elapsed_seconds": encoding.elapsed,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--indices", default="6,7,8")
  parser.add_argument("--truth-code", type=int, required=True)
  parser.add_argument("--timeout", type=float, default=15)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  indices = tuple(int(value) for value in args.indices.split(",") if value != "")
  payload = run(indices, args.truth_code, args.timeout, args.threads)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "indices", "truth_code",
    "maximum_absolute_coefficient", "nnz", "elapsed_seconds",
  )}))


if __name__ == "__main__":
  main()
