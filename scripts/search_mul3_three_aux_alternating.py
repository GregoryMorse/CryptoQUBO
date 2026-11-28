#!/usr/bin/env python3
"""Search a three-auxiliary 3x3 multiplier from an exact four-bit codebook."""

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
from compiler.multiplication_qubo import make_rectangular_multiplication_relation


def three_column_seed(
  certificate: Path,
  omitted_coordinate: int,
  direction: int | None = None,
) -> tuple[tuple[int, ...], ...]:
  if not 0 <= omitted_coordinate < 4:
    raise ValueError("omitted coordinate must be in 0..3")
  payload = json.loads(certificate.read_text(encoding="utf-8"))
  source = payload.get("encoding") or payload
  columns = source["auxiliary_truth_columns"]
  if len(columns) != 4 or any(len(column) != 1 << 12 for column in columns):
    raise ValueError("certificate does not contain a four-bit 3x3 codebook")
  columns = tuple(tuple(map(int, column)) for column in columns)
  if direction is None:
    return tuple(
      column for index, column in enumerate(columns)
      if index != omitted_coordinate
    )
  if not 1 <= direction < 16:
    raise ValueError("quotient direction must be a nonzero four-bit value")
  direction_bits = tuple((direction >> (3 - index)) & 1 for index in range(4))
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
  parser.add_argument("--certificate", type=Path)
  parser.add_argument("--omit", type=int, default=0)
  parser.add_argument("--direction", type=lambda value: int(value, 0))
  parser.add_argument("--random-codebook", action="store_true")
  parser.add_argument("--time-limit", type=float, default=1800)
  parser.add_argument("--iterations", type=int, default=300)
  parser.add_argument("--initial-rows", type=int, default=4096)
  parser.add_argument("--separation-batch-size", type=int, default=4096)
  parser.add_argument("--separation-rounds", type=int, default=2)
  parser.add_argument("--perturb-groups", type=int, default=8)
  parser.add_argument("--top-k", type=int, default=8)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--stable-separation", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  if args.random_codebook:
    initial = None
  else:
    if args.certificate is None:
      parser.error("--certificate is required unless --random-codebook is used")
    initial = three_column_seed(args.certificate, args.omit, args.direction)

  def report(event) -> None:
    print(json.dumps(event), flush=True)

  result = search_alternating_relation_qubo(
    make_rectangular_multiplication_relation(3, 3),
    12,
    3,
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
    stable_separation=args.stable_separation,
    progress=report,
  )
  payload = {
    "format": "cryptoqubo.mul3-three-aux-alternating.v1",
    "relation": "unsigned-3-by-3-multiplication",
    "auxiliaries": 3,
    "certificate": None if args.random_codebook else str(args.certificate),
    "omitted_coordinate": None if args.random_codebook else args.omit,
    "quotient_direction": None if args.random_codebook else args.direction,
    "random_codebook": args.random_codebook,
    "seed": args.seed,
    "stable_separation": args.stable_separation,
    **asdict(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(args.output)


if __name__ == "__main__":
  main()
