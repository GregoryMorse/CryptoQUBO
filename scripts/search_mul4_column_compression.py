#!/usr/bin/env python3
"""Search a 14-witness 4-by-4 QUBO with a compressed low column.

The schoolbook construction stores every partial product except ``p33``,
which is the least-significant output bit.  In the next column,

  p32 + p23 = y1 + 2*c2.

This scaffold removes both ``p32`` and ``p23`` and stores only the carry
``c2 = p32 & p23``.  It therefore has 13 remaining products plus one carry,
one fewer witness than schoolbook multiplication.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path

from compiler.scalable_exposure_qubo import (
  synthesize_fixed_multiplication_witness_qubo,
)


def _bit(value: int, coordinate: int) -> int:
  return (value >> (3 - coordinate)) & 1


def _partial_product(first: int, second: int):
  return lambda left, right: (
    _bit(left, first) & _bit(right, second)
  )


def _low_column_carry(left: int, right: int) -> int:
  return (
    _bit(left, 3) & _bit(right, 2)
    & _bit(left, 2) & _bit(right, 3)
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--time-limit", type=float, default=300)
  parser.add_argument("--separator-time", type=float, default=60)
  parser.add_argument("--resume", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  omitted = {(3, 3), (3, 2), (2, 3)}
  products = tuple(
    (first, second)
    for first in range(4)
    for second in range(4)
    if (first, second) not in omitted
  )
  witnesses = (
    tuple(_partial_product(*product) for product in products)
    + (_low_column_carry,)
  )
  if len(witnesses) != 14:
    raise AssertionError("the compressed-column scaffold must have width 14")

  inherited = ()
  if args.resume is not None:
    saved = json.loads(args.resume.read_text())
    inherited = tuple(saved["result"].get("cut_row_indices", ()))

  result = synthesize_fixed_multiplication_witness_qubo(
    4,
    4,
    witnesses,
    time_limit=args.time_limit,
    separator_time_limit=args.separator_time,
    initial_cut_rows=inherited,
    progress=lambda event: print(json.dumps(event), flush=True),
  )
  payload = {
    "scaffold": "13 partial products plus the weight-2 column carry",
    "products": products,
    "carry": "p32 & p23",
    "result": asdict(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n")
  print(args.output)


if __name__ == "__main__":
  main()
