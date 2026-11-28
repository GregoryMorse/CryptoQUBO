#!/usr/bin/env python3
"""Find a nonnegative quadratic that removes the low3 alternate zero state."""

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


def low3_alternate_separator_problem():
  """Return a ternary-care problem: canonical zero, alternate positive."""

  size = 1 << 14
  table = [False] * size
  care = [False] * size

  def row_index(bits) -> int:
    row = 0
    for bit in bits:
      row = row << 1 | int(bit)
    return row

  canonical_rows = []
  for left in range(8):
    for right in range(8):
      low = left * right & 7
      low_total = sum(
        (
          ((left >> first) & 1) & ((right >> second) & 1)
        ) << (first + second)
        for first in range(3)
        for second in range(3)
        if first + second < 3
      )
      carry = low_total >> 3
      high_carry = carry >> 1 & 1
      state = (
        carry & 1,
        ((left & 1) & (right >> 1 & 1)) ^ high_carry,
        ((left & 1) & (right >> 2 & 1)) ^ high_carry,
        (left >> 1 & 1) & (right >> 1 & 1),
        ((left >> 2 & 1) & (right & 1)) ^ high_carry,
      )
      bits = (
        tuple(left >> bit & 1 for bit in range(3))
        + tuple(right >> bit & 1 for bit in range(3))
        + tuple(low >> bit & 1 for bit in range(3))
        + state
      )
      row = row_index(bits)
      canonical_rows.append(row)
      table[row] = True
      care[row] = True

  alternate_bits = (
    (0, 1, 0)  # left=2, little endian
    + (0, 0, 1)  # right=4, little endian
    + (0, 0, 0)
    + (1, 0, 1, 0, 0)
  )
  alternate_row = row_index(alternate_bits)
  if table[alternate_row]:
    raise AssertionError("alternate unexpectedly equals a canonical row")
  care[alternate_row] = True
  return tuple(table), tuple(care), tuple(canonical_rows), alternate_row


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--time-limit", type=float, default=600)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  table, care, canonical, alternate = low3_alternate_separator_problem()
  result = synthesize_fixed_witness_qubo(
    table,
    14,
    (),
    care_mask=care,
    time_limit=args.time_limit,
    maximum_iterations=1000,
    cut_batch_size=8192,
  )
  payload = {
    "format": "cryptoqubo.low3-alternate-separator.v1",
    "canonical_rows": list(canonical),
    "alternate_row": alternate,
    **asdict(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(args.output)


if __name__ == "__main__":
  main()
