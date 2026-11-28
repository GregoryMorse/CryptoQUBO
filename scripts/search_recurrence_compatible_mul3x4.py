#!/usr/bin/env python3
"""Search a 3x4 multiplier while preserving the learned 3x3 state.

The first four auxiliary coordinates are fixed to the exact 3x3-q4 witness
evaluated on the low three bits of the four-bit operand.  Three suffix
coordinates are inferred.  A SAT result is therefore an actual q4 -> q7
one-column transition certificate, unlike an unconstrained seven-bit
codebook whose state can be unrelated to the smaller tile.
"""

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


EXTENSION_COORDINATES = (0, 1, 2, 7, 8)


def recurrence_seed(
    extension_coordinates: tuple[int, int, int] = (0, 7, 8),
) -> tuple[tuple[int, ...], ...]:
  """Return four locked core columns followed by three learnable seeds."""

  if len(set(extension_coordinates)) != 3:
    raise ValueError("extension coordinates must be distinct")
  if any(index not in EXTENSION_COORDINATES for index in extension_coordinates):
    raise ValueError(f"extension coordinates must lie in {EXTENSION_COORDINATES}")
  masks = three_by_four_composed_masks()
  chosen = (3, 4, 5, 6, *extension_coordinates)
  return tuple(
    tuple((masks[index] >> row) & 1 for row in range(1 << 14))
    for index in chosen
  )


def parse_coordinates(text: str) -> tuple[int, int, int]:
  values = tuple(int(value) for value in text.split(",") if value)
  if len(values) != 3:
    raise argparse.ArgumentTypeError("exactly three coordinates are required")
  return values  # type: ignore[return-value]


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--extension-columns", type=parse_coordinates, default=(0, 7, 8))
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

  result = search_alternating_relation_qubo(
    make_rectangular_multiplication_relation(3, 4),
    14,
    7,
    initial_auxiliary_truth_columns=recurrence_seed(args.extension_columns),
    fixed_auxiliary_prefix=4,
    time_limit=args.time_limit,
    maximum_iterations=args.iterations,
    initial_rows=args.initial_rows,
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
    "format": "cryptoqubo.recurrence-compatible-mul3x4.v1",
    "relation": "unsigned-3-by-4-multiplication",
    "auxiliaries": 7,
    "locked_core_coordinates": 4,
    "learned_transition_coordinates": 3,
    "extension_seed_coordinates": list(args.extension_columns),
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
