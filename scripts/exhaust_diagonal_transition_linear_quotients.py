#!/usr/bin/env python3
"""Exhaust rank-two GF(2) quotients of an exact three-state diagonal tile."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.diagonal_multiplication_qubo import (
  DiagonalMultiplicationTransition,
)
from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo


def quotient_columns(
  columns: tuple[tuple[int, ...], ...], direction: int
) -> tuple[tuple[int, ...], ...]:
  """Quotient a three-coordinate codebook by one nonzero kernel vector."""

  if len(columns) != 3 or not 1 <= direction < 8:
    raise ValueError("expected three columns and direction in 1..7")
  bits = tuple((direction >> (2 - index)) & 1 for index in range(3))
  pivot = bits.index(1)
  pivot_column = columns[pivot]
  return tuple(
    tuple(
      value ^ (bits[index] & pivot_value)
      for value, pivot_value in zip(column, pivot_column)
    )
    for index, column in enumerate(columns)
    if index != pivot
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--source", type=Path, required=True)
  parser.add_argument("--start", type=int, default=1)
  parser.add_argument("--stop", type=int, default=8)
  parser.add_argument("--time-limit", type=float, default=300)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 1 <= args.start <= args.stop <= 8:
    parser.error("direction slice must lie in [1,8]")
  source = json.loads(args.source.read_text(encoding="utf-8"))
  encoding = source["result"]["encoding"]
  columns = tuple(
    tuple(map(int, column))
    for column in encoding["auxiliary_truth_columns"]
  )
  relation = DiagonalMultiplicationTransition(4)
  attempts = []
  winner = None
  for direction in range(args.start, args.stop):
    result = synthesize_fixed_witness_qubo(
      relation,
      relation.n,
      quotient_columns(columns, direction),
      time_limit=args.time_limit,
      maximum_iterations=3000,
      cut_batch_size=8192,
    )
    record = {"direction": direction, **asdict(result)}
    attempts.append(record)
    print(json.dumps({
      "direction": direction,
      "status": result.status,
      "iterations": result.iterations,
      "cuts": result.cuts,
    }), flush=True)
    if result.status == "sat":
      winner = record
      break
  payload = {
    "format": "cryptoqubo.diagonal-transition-linear-quotients.v1",
    "term_count": 4,
    "source": str(args.source),
    "direction_slice": [args.start, args.stop],
    "status": "sat" if winner else "not-found",
    "winner": winner,
    "attempts": attempts,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)


if __name__ == "__main__":
  main()
