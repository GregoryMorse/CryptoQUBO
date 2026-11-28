#!/usr/bin/env python3
"""Compile one circuit-selected six-bit-square codebook into a QUBO."""

from __future__ import annotations

from dataclasses import asdict
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo
from sat_qubo.binary_square import binary_square_relation_table


def _input_row(semantic_row: int) -> int:
  return (semantic_row >> 12) & 0b111111


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("cover", type=Path)
  parser.add_argument("--cover-index", type=int, default=0)
  parser.add_argument("--time-limit", type=float, default=300)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  cover = json.loads(args.cover.read_text(encoding="utf-8"))
  if cover.get("status") != "sat":
    raise ValueError("the circuit cover is not SAT")
  selections = cover.get("covers", (cover["selected"],))
  if not 0 <= args.cover_index < len(selections):
    raise ValueError("cover index is out of range")
  selected = selections[args.cover_index]
  circuit_columns = tuple(
    int(candidate["column"], 16) for candidate in selected
  )
  columns = tuple(
    tuple(
      (column >> _input_row(row)) & 1 for row in range(1 << 18)
    )
    for column in circuit_columns
  )
  result = synthesize_fixed_witness_qubo(
    binary_square_relation_table(6),
    18,
    columns,
    time_limit=args.time_limit,
    maximum_iterations=2000,
    cut_batch_size=4096,
    eager_constraints=True,
    minimize_l1=True,
  )
  payload = {
    "format": "cryptoqubo.trade-circuit-cover-certificate.v1",
    "relation": "unsigned-6-bit-square",
    "cover": str(args.cover),
    "cover_index": args.cover_index,
    "selected_expressions": [
      candidate["expression"] for candidate in selected
    ],
    "result": asdict(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )
  print(json.dumps({
    "status": result.status,
    "auxiliary_count": result.auxiliary_count,
    "elapsed": result.elapsed,
    "message": result.message,
  }, indent=2))
  print(args.output)


if __name__ == "__main__":
  main()
