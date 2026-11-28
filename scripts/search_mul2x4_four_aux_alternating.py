#!/usr/bin/env python3
"""Search a four-auxiliary 2x4 multiplier from the exact five-state family."""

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
from compiler.multiplication_qubo import (
  make_rectangular_multiplication_relation,
  two_by_k_carry_qubo,
)


def quotient_seed(direction: int) -> tuple[tuple[int, ...], ...]:
  """Project the exact five-state 2x4 codebook along one GF(2) direction."""

  if not 1 <= direction < 32:
    raise ValueError("direction must be a nonzero five-bit value")
  source = two_by_k_carry_qubo(4)
  columns = tuple(
    tuple((mask >> row) & 1 for row in range(1 << source.n))
    for mask in source.substitutions
  )
  direction_bits = tuple((direction >> (4 - index)) & 1 for index in range(5))
  pivot = direction_bits.index(1)
  return tuple(
    tuple(
      value ^ (direction_bits[index] & pivot_value)
      for value, pivot_value in zip(column, columns[pivot])
    )
    for index, column in enumerate(columns)
    if index != pivot
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--direction", type=lambda value: int(value, 0))
  parser.add_argument("--random-codebook", action="store_true")
  parser.add_argument("--time-limit", type=float, default=3600)
  parser.add_argument("--iterations", type=int, default=1200)
  parser.add_argument("--separation-rounds", type=int, default=4)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--stable-separation", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not args.random_codebook and args.direction is None:
    parser.error("--direction is required unless --random-codebook is used")
  initial = None if args.random_codebook else quotient_seed(args.direction)

  result = search_alternating_relation_qubo(
    make_rectangular_multiplication_relation(2, 4),
    12,
    4,
    initial_auxiliary_truth_columns=initial,
    time_limit=args.time_limit,
    maximum_iterations=args.iterations,
    initial_rows=4096,
    separation_batch_size=4096,
    separation_rounds_per_iteration=args.separation_rounds,
    perturb_groups=16,
    top_k=8,
    seed=args.seed,
    threads=args.threads,
    stable_separation=args.stable_separation,
    progress=lambda event: print(json.dumps(event), flush=True),
  )
  payload = {
    "format": "cryptoqubo.mul2x4-four-aux-alternating.v1",
    "relation": "unsigned-2-by-4-multiplication",
    "source_auxiliaries": 5,
    "target_auxiliaries": 4,
    "quotient_direction": None if args.random_codebook else args.direction,
    "random_codebook": args.random_codebook,
    "stable_separation": args.stable_separation,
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
