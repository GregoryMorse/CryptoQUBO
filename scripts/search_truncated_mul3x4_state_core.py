#!/usr/bin/env python3
"""Expose a 3x4 low-output multiplier using the learned seven-bit state."""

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
from compiler.alternating_relation_exposure_qubo import (
  search_alternating_relation_qubo,
)
from compiler.multiplication_qubo import _THREE_BY_FOUR_SEVEN_AUX_LABELS


def truncated_mul3x4_problem():
  """Return the low-three-bit relation and seven learned state columns."""

  table = []
  columns = [[0] * (1 << 10) for _ in range(7)]
  for row in range(1 << 10):
    first = row >> 7
    second = (row >> 3) & 0b1111
    low = row & 0b111
    valid = low == (first * second) & 0b111
    table.append(valid)
    if not valid:
      continue
    label = _THREE_BY_FOUR_SEVEN_AUX_LABELS[16 * first + second]
    for coordinate in range(7):
      columns[coordinate][row] = (label >> (6 - coordinate)) & 1
  return tuple(table), tuple(map(tuple, columns))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--time-limit", type=float, default=1800)
  parser.add_argument("--alternating", action="store_true")
  parser.add_argument("--random-codebook", action="store_true")
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  table, columns = truncated_mul3x4_problem()
  if args.alternating:
    def report(event) -> None:
      print(json.dumps(event), flush=True)

    result = search_alternating_relation_qubo(
      table,
      10,
      7,
      initial_auxiliary_truth_columns=(
        None if args.random_codebook else columns
      ),
      time_limit=args.time_limit,
      maximum_iterations=500,
      initial_rows=4096,
      separation_batch_size=4096,
      separation_rounds_per_iteration=2,
      perturb_groups=32,
      top_k=8,
      seed=args.seed,
      progress=report,
    )
  else:
    result = synthesize_fixed_witness_qubo(
      table,
      10,
      columns,
      time_limit=args.time_limit,
      maximum_iterations=3000,
      cut_batch_size=8192,
    )
  payload = {
    "format": "cryptoqubo.truncated-mul3x4-state-core.v1",
    "relation": "low3 = (a3*b4) mod 8",
    "state_bits": 7,
    "alternating": args.alternating,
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
