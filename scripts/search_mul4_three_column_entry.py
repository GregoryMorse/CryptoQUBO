#!/usr/bin/env python3
"""Search the 7-product entry tile for a 14-auxiliary 4-by-4 QUBO."""

from __future__ import annotations

import argparse
from dataclasses import asdict
from itertools import combinations
import json
from pathlib import Path

from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo


PRODUCTS = (
  (0, 1, 1), (1, 0, 1),
  (0, 2, 2), (1, 1, 2), (2, 0, 2),
  (0, 3, 4), (1, 2, 4), (2, 1, 4), (3, 0, 4),
)


def _integer(bits) -> int:
  value = 0
  for bit in bits:
    value = (value << 1) | int(bit)
  return value


def _relation(*row) -> bool:
  left = row[:4]
  right = row[4:8]
  outputs = row[8:11]  # y1,y2,y3, least-significant column first
  carry = _integer(row[11:13])
  source = sum(
    weight * left[first] * right[second]
    for first, second, weight in PRODUCTS
  )
  target = sum((1 << index) * bit for index, bit in enumerate(outputs))
  return source == target + 8 * carry


def _product_columns() -> tuple[tuple[int, ...], ...]:
  columns = []
  for first, second, _weight in PRODUCTS:
    column = []
    for row_index in range(1 << 13):
      row = tuple(
        (row_index >> shift) & 1 for shift in reversed(range(13))
      )
      column.append(row[first] & row[4 + second])
    columns.append(tuple(column))
  return tuple(columns)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--start", type=int, default=1)
  parser.add_argument("--max-candidates", type=int, default=36)
  parser.add_argument("--candidate-time", type=float, default=30)
  parser.add_argument("--feasibility-only", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  omissions = tuple(combinations(range(9), 2))
  start = max(0, args.start - 1)
  stop = min(len(omissions), start + args.max_candidates)
  columns = _product_columns()
  attempts = []
  for index in range(start, stop):
    omitted = omissions[index]
    selected = tuple(value for value in range(9) if value not in omitted)
    result = synthesize_fixed_witness_qubo(
      _relation,
      13,
      tuple(columns[value] for value in selected),
      time_limit=args.candidate_time,
      cut_batch_size=4096,
      minimize_l1=not args.feasibility_only,
    )
    record = {
      "candidate": index + 1,
      "omitted": omitted,
      "selected": selected,
      "result": asdict(result),
    }
    attempts.append(record)
    payload = {
      "products": PRODUCTS,
      "status": "sat" if result.status == "sat" else "not-found",
      "attempts": attempts,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2) + "\n")
    print(json.dumps({
      "candidate": index + 1,
      "omitted": omitted,
      "status": result.status,
      "iterations": result.iterations,
      "cuts": result.cuts,
      "seconds": result.elapsed,
    }), flush=True)
    if result.status == "sat":
      break
  print(args.output)


if __name__ == "__main__":
  main()
