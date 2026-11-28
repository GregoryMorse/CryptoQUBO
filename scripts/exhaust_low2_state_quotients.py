#!/usr/bin/env python3
"""Exhaust one-bit GF(2) quotients of the exact two-state low2 stream."""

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


def low2_multiplication_problem():
  table = []
  columns = [[0] * (1 << 6) for _ in range(2)]
  for row in range(1 << 6):
    left = row >> 4
    right = (row >> 2) & 3
    low = row & 3
    valid = low == left * right & 3
    table.append(valid)
    if not valid:
      continue
    total = (
      (left & 1) * (right & 1)
      + 2 * (
        (left & 1) * (right >> 1 & 1)
        + (left >> 1 & 1) * (right & 1)
      )
    )
    columns[0][row] = total >> 2
    columns[1][row] = (left & 1) * (right >> 1 & 1)
  return tuple(table), tuple(map(tuple, columns))


def low2_quotient_column(direction: int):
  if direction not in (1, 2, 3):
    raise ValueError("direction must be a nonzero two-bit word")
  _table, source = low2_multiplication_problem()
  bits = (direction >> 1 & 1, direction & 1)
  pivot = bits.index(1)
  other = 1 - pivot
  return tuple(
    source[other][row] ^ (bits[other] & source[pivot][row])
    for row in range(1 << 6)
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  table, _columns = low2_multiplication_problem()
  attempts = []
  for direction in (1, 2, 3):
    result = synthesize_fixed_witness_qubo(
      table,
      6,
      (low2_quotient_column(direction),),
      time_limit=120,
      maximum_iterations=1000,
      cut_batch_size=1024,
    )
    attempts.append({
      "direction": direction,
      "direction_bits": f"{direction:02b}",
      "status": result.status,
      "encoding": asdict(result) if result.status == "sat" else None,
    })
  payload = {
    "format": "cryptoqubo.low2-state-quotients.v1",
    "relation": "low2 = (a2*b2) mod 4",
    "attempts": attempts,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(args.output)


if __name__ == "__main__":
  main()
