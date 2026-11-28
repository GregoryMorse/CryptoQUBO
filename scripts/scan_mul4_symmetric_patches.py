#!/usr/bin/env python3
"""Screen symmetric two-row patches of a 14-product 4-by-4 scaffold."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from compiler.scalable_exposure_qubo import (
  synthesize_fixed_multiplication_witness_qubo,
)


def _partial_product(first: int, second: int):
  return lambda left, right: (
    ((left >> (3 - first)) & 1) & ((right >> (3 - second)) & 1)
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("checkpoint", type=Path)
  parser.add_argument("--candidate-time", type=float, default=8)
  parser.add_argument("--separator-time", type=float, default=2)
  parser.add_argument("--start", type=int, default=1)
  parser.add_argument("--max-candidates", type=int, default=120)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  saved = json.loads(args.checkpoint.read_text())
  attempt = saved["attempts"][-1]
  products = tuple(tuple(pair) for pair in attempt["products"])
  if len(products) != 14:
    raise ValueError("the source checkpoint is not a 14-product scaffold")
  cut_rows = tuple(attempt["result"]["cut_row_indices"])
  scaffold_products = products[:-1]
  seed_product = products[-1]
  scaffold = tuple(_partial_product(*pair) for pair in scaffold_products)
  seed = _partial_product(*seed_product)

  pairs = tuple(
    (first, second)
    for first in range(16)
    for second in range(first + 1, 16)
  )
  attempts = []
  stop = min(len(pairs), args.start - 1 + args.max_candidates)
  for candidate_index in range(args.start - 1, stop):
      first, second = pairs[candidate_index]
      flips = {(first, second), (second, first)}

      def patched(left, right, flips=flips):
        return seed(left, right) ^ int((left, right) in flips)

      result = synthesize_fixed_multiplication_witness_qubo(
        4,
        4,
        scaffold + (patched,),
        time_limit=args.candidate_time,
        separator_time_limit=args.separator_time,
        maximum_iterations=1,
        initial_cut_rows=cut_rows,
        neighborhood_radius_one=False,
        compute_iis=False,
      )
      record = {
        "candidate": candidate_index + 1,
        "flips": sorted(flips),
        "status": result.status,
        "iterations": result.iterations,
        "cuts": result.cuts,
        "seconds": result.elapsed,
      }
      attempts.append(record)
      print(json.dumps(record), flush=True)

  payload = {
    "source_checkpoint": str(args.checkpoint),
    "scaffold_products": scaffold_products,
    "seed_product": seed_product,
    "source_cuts": len(cut_rows),
    "survivors": [attempt for attempt in attempts
                  if attempt["status"] != "infeasible"],
    "attempts": attempts,
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered)
    print(args.output)


if __name__ == "__main__":
  main()
