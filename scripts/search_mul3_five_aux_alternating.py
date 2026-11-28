#!/usr/bin/env python3
"""Learn a nonlinear five-bit 3x3 multiplier codebook by alternating LP."""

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
  three_by_three_sparse_patch_masks,
)
from scripts.search_mul3_five_aux_linear_quotients import (
  linear_quotient_columns,
)


def _omitted_columns(index: int) -> tuple[tuple[int, ...], ...]:
  if not 0 <= index < 6:
    raise ValueError("omitted witness must be in 0..5")
  return tuple(
    tuple((mask >> row) & 1 for row in range(1 << 12))
    for coordinate, mask in enumerate(three_by_three_sparse_patch_masks())
    if coordinate != index
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "--initial", choices=("injective-linear", "omit", "random"),
    default="injective-linear",
  )
  parser.add_argument("--direction", type=lambda value: int(value, 0), default=50)
  parser.add_argument("--omit", type=int, default=5)
  parser.add_argument("--time-limit", type=float, default=900)
  parser.add_argument("--iterations", type=int, default=200)
  parser.add_argument("--initial-rows", type=int, default=4096)
  parser.add_argument("--separation-batch-size", type=int, default=4096)
  parser.add_argument("--separation-rounds", type=int, default=2)
  parser.add_argument("--perturb-groups", type=int, default=8)
  parser.add_argument("--top-k", type=int, default=8)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  if args.initial == "injective-linear":
    initial = linear_quotient_columns(args.direction)
  elif args.initial == "omit":
    initial = _omitted_columns(args.omit)
  else:
    initial = None

  def report(event) -> None:
    print(json.dumps(event), flush=True)

  result = search_alternating_relation_qubo(
    make_rectangular_multiplication_relation(3, 3),
    12,
    5,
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
    "format": "cryptoqubo.mul3-five-aux-alternating.v1",
    "relation": "unsigned-3-by-3-multiplication",
    "auxiliaries": 5,
    "initial": args.initial,
    "direction": args.direction if args.initial == "injective-linear" else None,
    "omit": args.omit if args.initial == "omit" else None,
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
