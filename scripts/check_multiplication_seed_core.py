#!/usr/bin/env python3
"""Check exact exposure of a fixed multiplication codebook on a true-row core."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo
from compiler.multiplication_qubo import make_rectangular_multiplication_relation


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--first-bits", type=int, required=True)
  parser.add_argument("--second-bits", type=int, required=True)
  parser.add_argument("--row-source", type=Path, required=True)
  parser.add_argument("--seed-certificate", type=Path, required=True)
  parser.add_argument("--time-limit", type=float, default=600)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  input_count = 2 * (args.first_bits + args.second_bits)
  relation = make_rectangular_multiplication_relation(
    args.first_bits, args.second_bits
  )
  rows_payload = json.loads(args.row_source.read_text(encoding="utf-8"))
  witness_rows = tuple(sorted(map(int, rows_payload["witness_rows"])))
  table = tuple(bool(relation(*(
    (row >> (input_count - 1 - bit)) & 1 for bit in range(input_count)
  ))) for row in range(1 << input_count))
  if any(not table[row] for row in witness_rows):
    parser.error("row source contains a false multiplication row")
  witness_set = frozenset(witness_rows)
  care = tuple(not expected or row in witness_set
               for row, expected in enumerate(table))

  seed_payload = json.loads(
    args.seed_certificate.read_text(encoding="utf-8")
  )
  seed_result = seed_payload.get("result", seed_payload)
  seed_encoding = seed_result.get("encoding")
  if seed_result.get("status") != "sat" or seed_encoding is None:
    parser.error("seed certificate does not contain an exact SAT encoding")
  columns = tuple(
    tuple(map(int, column))
    for column in seed_encoding["auxiliary_truth_columns"]
  )
  result = synthesize_fixed_witness_qubo(
    table,
    input_count,
    columns,
    care_mask=care,
    time_limit=args.time_limit,
    maximum_iterations=10000,
    cut_batch_size=8192,
  )
  payload = {
    "format": "cryptoqubo.multiplication-fixed-core.v1",
    "first_bits": args.first_bits,
    "second_bits": args.second_bits,
    "free_bits": len(columns),
    "witness_rows": witness_rows,
    "row_source": str(args.row_source),
    "seed_certificate": str(args.seed_certificate),
    "result": {
      "status": result.status,
      "encoding": asdict(result) if result.status == "sat" else None,
      "elapsed": result.elapsed,
      "message": result.message,
    },
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    "status": result.status,
    "message": result.message,
    "elapsed": result.elapsed,
  }))


if __name__ == "__main__":
  main()
