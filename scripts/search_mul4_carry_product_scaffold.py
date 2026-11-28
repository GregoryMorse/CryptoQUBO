#!/usr/bin/env python3
"""Search 4-by-4 multiplication with nine carry bits and five products."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path

from compiler.scalable_exposure_qubo import (
  synthesize_fixed_multiplication_witness_qubo,
)


def _parse_pairs(value: str) -> tuple[tuple[int, int], ...]:
  return tuple(
    tuple(int(coordinate) for coordinate in item.split(":"))
    for item in value.split(",")
  )


def _partial_product(first: int, second: int):
  return lambda left, right: (
    ((left >> (3 - first)) & 1) & ((right >> (3 - second)) & 1)
  )


def _column_carries(left: int, right: int) -> tuple[int, ...]:
  """Return c2..c6 as ordinary little-endian binary fields (1,2,2,2,2)."""

  carry = 0
  result = []
  product = left * right
  for column in range(7):
    total = carry
    for left_shift in range(4):
      right_shift = column - left_shift
      if 0 <= right_shift < 4:
        total += ((left >> left_shift) & 1) * (
          (right >> right_shift) & 1
        )
    if (total & 1) != ((product >> column) & 1):
      raise AssertionError("column carry recurrence is inconsistent")
    carry = total >> 1
    if column == 1:
      result.append(carry)
    elif 2 <= column <= 5:
      result.extend((carry & 1, (carry >> 1) & 1))
  if carry != ((product >> 7) & 1):
    raise AssertionError("final carry is not the high product bit")
  if len(result) != 9:
    raise AssertionError("4-by-4 carry width must be nine")
  return tuple(result)


def _carry_function(index: int):
  return lambda left, right: _column_carries(left, right)[index]


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument(
    "--products",
    type=_parse_pairs,
    default=((3, 2), (2, 2), (2, 1), (1, 1), (1, 0)),
    help="five MSB-indexed partial-product coordinates",
  )
  parser.add_argument("--time-limit", type=float, default=300)
  parser.add_argument("--separator-time", type=float, default=60)
  parser.add_argument("--resume", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if len(args.products) != 5 or len(set(args.products)) != 5:
    raise ValueError("exactly five distinct partial products are required")
  if any(len(pair) != 2 or any(not 0 <= value < 4 for value in pair)
         for pair in args.products):
    raise ValueError("partial products must be 4-by-4 coordinates")

  witnesses = (
    tuple(_carry_function(index) for index in range(9))
    + tuple(_partial_product(*product) for product in args.products)
  )
  inherited = ()
  if args.resume is not None:
    saved = json.loads(args.resume.read_text())
    if tuple(tuple(pair) for pair in saved["products"]) != args.products:
      raise ValueError("resume products do not match --products")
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
    "scaffold": "nine binary column-carry bits plus five partial products",
    "carry_widths": (1, 2, 2, 2, 2),
    "products": args.products,
    "result": asdict(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n")
  print(args.output)


if __name__ == "__main__":
  main()
