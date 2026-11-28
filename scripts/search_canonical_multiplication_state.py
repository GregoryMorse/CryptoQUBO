#!/usr/bin/env python3
"""Search compact multipliers with a threshold-plus-puncture state prefix."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.alternating_relation_exposure_qubo import search_alternating_relation_qubo
from compiler.multiplication_qubo import (
  make_rectangular_multiplication_relation,
  three_by_four_seven_aux_masks,
  three_by_three_four_aux_masks,
)


def canonical_state(first: int, second: int, *, transpose: bool = False) -> tuple[int, int]:
  """Return the robust threshold and rare-puncture coordinates."""

  a, b = (second, first) if transpose else (first, second)
  threshold = int(
    ((b >> 1) & 1)
    and sum(((a & 1), 1 - ((a >> 1) & 1), 1 - (b & 1))) >= 2
  )
  return threshold, int(a == 5 and b == 3)


def canonical_seed(
    second_width: int,
    *,
    transpose: bool = False,
) -> tuple[tuple[int, ...], ...]:
  """Return two locked canonical columns and learned-codebook suffix seeds."""

  if second_width not in (3, 4):
    raise ValueError("the checked-in canonical seeds support widths 3 and 4")
  product_width = 3 + second_width
  input_count = 2 * product_width
  masks = (
    three_by_three_four_aux_masks()
    if second_width == 3 else three_by_four_seven_aux_masks()
  )
  auxiliary_count = 4 if second_width == 3 else 7
  # The stable coordinate is old coordinate 3 and new coordinate 5.  Exclude
  # it from the suffix seed because it is already present canonically.
  excluded = 3 if second_width == 3 else 5
  suffix_masks = tuple(mask for index, mask in enumerate(masks) if index != excluded)
  suffix_masks = suffix_masks[:auxiliary_count - 2]
  columns = [[0] * (1 << input_count) for _ in range(auxiliary_count)]
  for row in range(1 << input_count):
    first = row >> (second_width + product_width)
    second = (row >> product_width) & ((1 << second_width) - 1)
    threshold, puncture = canonical_state(
      first, second & 0b111, transpose=transpose
    )
    columns[0][row] = threshold
    columns[1][row] = puncture
    for index, mask in enumerate(suffix_masks, start=2):
      columns[index][row] = (mask >> row) & 1
  return tuple(tuple(column) for column in columns)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--second-width", type=int, choices=(3, 4), required=True)
  parser.add_argument("--transpose-state", action="store_true")
  parser.add_argument("--time-limit", type=float, default=3600)
  parser.add_argument("--iterations", type=int, default=250)
  parser.add_argument("--initial-rows", type=int, default=8192)
  parser.add_argument("--separation-batch-size", type=int, default=8192)
  parser.add_argument("--separation-rounds", type=int, default=2)
  parser.add_argument("--perturb-groups", type=int, default=16)
  parser.add_argument("--top-k", type=int, default=8)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  def report(event) -> None:
    print(json.dumps(event), flush=True)

  auxiliary_count = 4 if args.second_width == 3 else 7
  input_count = 2 * (3 + args.second_width)
  result = search_alternating_relation_qubo(
    make_rectangular_multiplication_relation(3, args.second_width),
    input_count,
    auxiliary_count,
    initial_auxiliary_truth_columns=canonical_seed(
      args.second_width, transpose=args.transpose_state
    ),
    fixed_auxiliary_prefix=2,
    time_limit=args.time_limit,
    maximum_iterations=args.iterations,
    initial_rows=min(args.initial_rows, 1 << (input_count + auxiliary_count)),
    separation_batch_size=args.separation_batch_size,
    separation_rounds_per_iteration=args.separation_rounds,
    perturb_groups=args.perturb_groups,
    top_k=args.top_k,
    seed=args.seed,
    threads=args.threads,
    stable_separation=True,
    progress=report,
  )
  payload = {
    "format": "cryptoqubo.canonical-multiplication-state-search.v1",
    "relation": f"unsigned-3-by-{args.second_width}-multiplication",
    "auxiliaries": auxiliary_count,
    "fixed_state": [
      "b1 & majority(a0, not a1, not b0)",
      "(a == 5) & (b == 3)",
    ],
    "transpose_state": args.transpose_state,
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
