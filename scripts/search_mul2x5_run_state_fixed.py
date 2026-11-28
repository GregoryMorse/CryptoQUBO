#!/usr/bin/env python3
"""Test explicit five-state lifts of the exact 2x4 run codebook at 2x5."""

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
from compiler.multiplication_qubo import (
  make_rectangular_multiplication_relation,
)


_BEST_TWO_BY_FOUR_LABELS = (
  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  0, 8, 4, 12, 1, 9, 5, 13, 0, 8, 4, 12, 1, 9, 5, 13,
  0, 8, 4, 2, 1, 9, 10, 2, 0, 8, 4, 10, 1, 9, 11, 3,
)


_BASE_VARIANTS = (
  "best-extend",
  "simple-extend",
  "patch2",
  "patch-xor",
  "patch-or",
  "shear-xor",
  "shear-or",
  "patch2-sparse-c0",
  "patch2-sparse-c1",
  "patch2-sparse-c2",
  "patch2-sparse-c3",
  "patch2-sparse-c4",
)
VARIANTS = _BASE_VARIANTS + tuple(
  f"patch2-sparse-d{delta}" for delta in range(1, 32)
)


def run_state_values(first: int, second: int, variant: str) -> tuple[int, ...]:
  """Return one proposed five-bit code for a valid 2x5 operand pair."""

  if variant not in VARIANTS:
    raise ValueError(f"unknown run-state variant {variant!r}")
  a0 = first & 1
  a1 = first >> 1 & 1
  bits = tuple(second >> bit & 1 for bit in range(5))

  def boundary(bit: int) -> int:
    previous = bits[bit - 1] if bit else 0
    return a1 & bits[bit] & (1 ^ (a0 & previous))

  def patch(bit: int) -> int:
    return a1 & a0 & bits[bit] & (bits[bit - 1] | bits[bit + 1])

  r0, r1, r2, r3 = (boundary(bit) for bit in range(4))
  p1, p2 = patch(1), patch(2)
  if variant == "best-extend":
    label = _BEST_TWO_BY_FOUR_LABELS[16 * first + (second & 15)]
    return tuple((label >> (3 - bit)) & 1 for bit in range(4)) + (r3,)
  if variant == "simple-extend":
    return r0, r1, r2, p1, r3
  if variant == "patch2" or variant.startswith("patch2-sparse-c"):
    values = [r0, r1, r2, p2, r3]
    if variant != "patch2" and first == 3 and (second & 7) == 3:
      coordinate = int(variant.removeprefix("patch2-sparse-c"))
      values[coordinate] ^= 1
    return tuple(values)
  if variant.startswith("patch2-sparse-d"):
    values = [r0, r1, r2, p2, r3]
    if first == 3 and (second & 7) == 3:
      delta = int(variant.removeprefix("patch2-sparse-d"))
      values = [
        value ^ (delta >> (4 - coordinate) & 1)
        for coordinate, value in enumerate(values)
      ]
    return tuple(values)
  if variant == "patch-xor":
    return r0, r1, r2, r3, p1 ^ p2
  if variant == "patch-or":
    return r0, r1, r2, r3, p1 | p2
  if variant == "shear-xor":
    return r0, r1, r2 ^ p1, r3 ^ p2, p1 ^ p2
  return r0, r1, r2 ^ p1, r3 ^ p2, p1 | p2


def run_state_columns(variant: str) -> tuple[tuple[int, ...], ...]:
  columns = [[] for _ in range(5)]
  for row in range(1 << 14):
    first = row >> 12 & 3
    second = row >> 7 & 31
    product = row & 127
    values = (
      run_state_values(first, second, variant)
      if product == first * second
      else (0,) * 5
    )
    for column, value in zip(columns, values):
      column.append(value)
  return tuple(map(tuple, columns))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--variant", choices=VARIANTS, required=True)
  parser.add_argument("--time-limit", type=float, default=900)
  parser.add_argument("--iterations", type=int, default=1000)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  result = synthesize_fixed_witness_qubo(
    make_rectangular_multiplication_relation(2, 5),
    14,
    run_state_columns(args.variant),
    time_limit=args.time_limit,
    maximum_iterations=args.iterations,
    cut_batch_size=8192,
    eager_constraints=False,
    minimize_l1=True,
  )
  payload = {
    "format": "cryptoqubo.mul2x5-run-state-fixed.v1",
    "relation": "unsigned-2-by-5-multiplication",
    "variant": args.variant,
    "target_auxiliaries": 5,
    **asdict(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({"variant": args.variant, "status": result.status}))
  print(args.output)


if __name__ == "__main__":
  main()
