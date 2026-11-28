#!/usr/bin/env python3
"""Compress the constructive nine-bit 3x4 multiplier codebook to eight bits."""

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
  three_by_four_composed_masks,
)


def eight_column_seed(
  omitted_coordinate: int,
) -> tuple[tuple[int, ...], ...]:
  if not 0 <= omitted_coordinate < 9:
    raise ValueError("omitted coordinate must be in 0..8")
  return tuple(
    tuple((mask >> row) & 1 for row in range(1 << 14))
    for index, mask in enumerate(three_by_four_composed_masks())
    if index != omitted_coordinate
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--omit", type=int, required=True)
  parser.add_argument("--time-limit", type=float, default=3600)
  parser.add_argument("--iterations", type=int, default=200)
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

  result = search_alternating_relation_qubo(
    make_rectangular_multiplication_relation(3, 4),
    14,
    8,
    initial_auxiliary_truth_columns=eight_column_seed(args.omit),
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
    "format": "cryptoqubo.mul3x4-eight-aux-alternating.v1",
    "relation": "unsigned-3-by-4-multiplication",
    "auxiliaries": 8,
    "seed_family": "composed-nine-auxiliary-certificate",
    "omitted_coordinate": args.omit,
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
