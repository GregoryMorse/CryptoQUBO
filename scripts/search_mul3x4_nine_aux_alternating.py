#!/usr/bin/env python3
"""Learn a nine-auxiliary 3x4 multiplier from the exact ten-bit codebook."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.alternating_relation_exposure_qubo import (
  search_alternating_relation_qubo,
)


def multiplication_3x4_relation(*values: int | bool) -> bool:
  if len(values) != 14:
    raise TypeError(f"expected 14 arguments, got {len(values)}")
  left = sum(int(values[index]) << index for index in range(3))
  right = sum(int(values[3 + index]) << index for index in range(4))
  output = sum(int(values[7 + index]) << index for index in range(7))
  return left * right == output


def ten_auxiliary_labels() -> tuple[int, ...]:
  """Return the windowed construction's ten-bit label on all semantic rows."""

  labels = [0] * (1 << 14)
  witnessed_pairs = (
    (1, 0),
    (0, 3), (1, 1), (1, 2), (1, 3),
    (2, 0), (2, 1), (2, 2), (2, 3),
  )
  for left in range(8):
    for right in range(16):
      output = left * right
      semantic = left | (right << 3) | (output << 7)
      a0, a1 = left & 1, (left >> 1) & 1
      b0, b1 = right & 1, (right >> 1) & 1
      low_two_columns = a0 * b0 + 2 * (a0 * b1 + a1 * b0)
      carry2 = (low_two_columns - (output & 3)) >> 2
      bits = [carry2]
      bits.extend(
        ((left >> first) & 1) & ((right >> second) & 1)
        for first, second in witnessed_pairs
      )
      labels[semantic] = sum(bit << index for index, bit in enumerate(bits))
  return tuple(labels)


def rank_nine_quotient_columns(direction: int) -> tuple[tuple[int, ...], ...]:
  if not 0 < direction < 1 << 10:
    raise ValueError("direction must be a nonzero ten-bit word")
  labels = ten_auxiliary_labels()
  pivot = (direction & -direction).bit_length() - 1
  return tuple(
    tuple(
      ((label >> index) & 1)
      ^ (((direction >> index) & 1) & ((label >> pivot) & 1))
      for label in labels
    )
    for index in range(10)
    if index != pivot
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--direction", type=lambda value: int(value, 0), default=65)
  parser.add_argument("--random-codebook", action="store_true")
  parser.add_argument("--time-limit", type=float, default=1800)
  parser.add_argument("--iterations", type=int, default=100)
  parser.add_argument("--initial-rows", type=int, default=8192)
  parser.add_argument("--separation-batch-size", type=int, default=8192)
  parser.add_argument("--separation-rounds", type=int, default=2)
  parser.add_argument("--perturb-groups", type=int, default=8)
  parser.add_argument("--top-k", type=int, default=8)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  initial = None if args.random_codebook else rank_nine_quotient_columns(
    args.direction
  )

  def report(event) -> None:
    print(json.dumps(event), flush=True)

  result = search_alternating_relation_qubo(
    multiplication_3x4_relation,
    14,
    9,
    initial_auxiliary_truth_columns=initial,
    time_limit=args.time_limit,
    maximum_iterations=args.iterations,
    initial_rows=args.initial_rows,
    separation_batch_size=args.separation_batch_size,
    separation_rounds_per_iteration=args.separation_rounds,
    perturb_groups=args.perturb_groups,
    top_k=args.top_k,
    seed=args.seed,
    threads=args.threads,
    progress=report,
  )
  payload = {
    "format": "cryptoqubo.mul3x4-nine-aux-alternating.v1",
    "relation": "unsigned-3-by-4-multiplication",
    "auxiliaries": 9,
    "direction": None if args.random_codebook else args.direction,
    "random_codebook": args.random_codebook,
    "seed": args.seed,
    **asdict(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(args.output)


if __name__ == "__main__":
  main()
