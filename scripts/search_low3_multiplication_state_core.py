#!/usr/bin/env python3
"""Compress the exact six-state low-three-bit multiplication transducer."""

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
from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo


STATE_NAMES = (
  "carry3.b0",
  "carry3.b1",
  "a0*b1",
  "a0*b2",
  "a1*b1",
  "a2*b0",
)


def low3_multiplication_problem():
  """Return ``low3=(a3*b3) mod 8`` and the exact mined six-state seed."""

  table = []
  columns = [[0] * (1 << 9) for _ in STATE_NAMES]
  for row in range(1 << 9):
    first = row >> 6
    second = (row >> 3) & 0b111
    low = row & 0b111
    valid = low == (first * second) & 0b111
    table.append(valid)
    if not valid:
      continue
    low_total = sum(
      (
        ((first >> left) & 1) & ((second >> right) & 1)
      ) << (left + right)
      for left in range(3)
      for right in range(3)
      if left + right < 3
    )
    carry = low_total >> 3
    values = (
      carry & 1,
      carry >> 1 & 1,
      (first & 1) & (second >> 1 & 1),
      (first & 1) & (second >> 2 & 1),
      (first >> 1 & 1) & (second >> 1 & 1),
      (first >> 2 & 1) & (second & 1),
    )
    for index, value in enumerate(values):
      columns[index][row] = value
  return tuple(table), tuple(map(tuple, columns))


def low3_linear_quotient_columns(
  direction: int,
) -> tuple[tuple[int, ...], ...]:
  """Return the canonical five-bit GF(2) quotient with this kernel."""

  if not 0 < direction < 64:
    raise ValueError("direction must be a nonzero six-bit word")
  _table, source = low3_multiplication_problem()
  direction_bits = tuple(
    direction >> (5 - coordinate) & 1 for coordinate in range(6)
  )
  pivot = direction_bits.index(1)
  return tuple(
    tuple(
      source[coordinate][row]
      ^ (direction_bits[coordinate] & source[pivot][row])
      for row in range(1 << 9)
    )
    for coordinate in range(6)
    if coordinate != pivot
  )


def low3_rank_four_quotient_columns(
  direction: int,
) -> tuple[tuple[int, ...], ...]:
  """Quotient the exact five-state kernel-29 codebook to four bits."""

  if not 0 < direction < 32:
    raise ValueError("direction must be a nonzero five-bit word")
  source = low3_linear_quotient_columns(29)
  direction_bits = tuple(
    direction >> (4 - coordinate) & 1 for coordinate in range(5)
  )
  pivot = direction_bits.index(1)
  return tuple(
    tuple(
      source[coordinate][row]
      ^ (direction_bits[coordinate] & source[pivot][row])
      for row in range(1 << 9)
    )
    for coordinate in range(5)
    if coordinate != pivot
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--auxiliaries", type=int, choices=(3, 4, 5), required=True)
  parser.add_argument("--omit", type=int)
  parser.add_argument("--keep", default="")
  parser.add_argument("--random-codebook", action="store_true")
  parser.add_argument("--fixed", action="store_true")
  parser.add_argument("--time-limit", type=float, default=1800)
  parser.add_argument("--iterations", type=int, default=500)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  table, columns = low3_multiplication_problem()
  kept = tuple(int(value) for value in args.keep.split(",") if value)
  if args.random_codebook:
    initial = None
    kept = ()
  elif kept:
    if len(kept) != args.auxiliaries or len(set(kept)) != len(kept):
      parser.error("--keep must name exactly --auxiliaries unique coordinates")
    initial = tuple(columns[index] for index in kept)
  elif args.auxiliaries == 5 and args.omit is not None:
    if not 0 <= args.omit < 6:
      parser.error("--omit is outside 0..5")
    kept = tuple(index for index in range(6) if index != args.omit)
    initial = tuple(columns[index] for index in kept)
  else:
    parser.error("use --random-codebook, --keep, or a five-state --omit")

  if args.fixed:
    if initial is None:
      parser.error("--fixed needs a structural --omit or --keep codebook")
    result = synthesize_fixed_witness_qubo(
      table,
      9,
      initial,
      time_limit=args.time_limit,
      maximum_iterations=args.iterations,
      cut_batch_size=4096,
    )
  else:
    def report(event) -> None:
      print(json.dumps(event), flush=True)

    result = search_alternating_relation_qubo(
      table,
      9,
      args.auxiliaries,
      initial_auxiliary_truth_columns=initial,
      time_limit=args.time_limit,
      maximum_iterations=args.iterations,
      initial_rows=4096,
      separation_batch_size=4096,
      separation_rounds_per_iteration=2,
      perturb_groups=32,
      top_k=8,
      seed=args.seed,
      progress=report,
    )
  payload = {
    "format": "cryptoqubo.low3-multiplication-state-core.v1",
    "relation": "low3 = (a3*b3) mod 8",
    "auxiliaries": args.auxiliaries,
    "initial_coordinates": list(kept),
    "initial_coordinate_names": [STATE_NAMES[index] for index in kept],
    "random_codebook": args.random_codebook,
    "fixed_codebook": args.fixed,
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
