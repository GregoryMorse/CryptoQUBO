#!/usr/bin/env python3
"""Expose one high 4x4 product bit from the exact five-state low core."""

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


def mul4_streaming_output_bit_problem(output_bit: int):
  """Return bit relation and care mask on all five reachable core states."""

  if not 3 <= output_bit <= 7:
    raise ValueError("the high output bit must lie in 3..7")
  input_count = 14  # a4, b4, five core states, one output bit
  table = []
  care = []
  for row in range(1 << input_count):
    first = row >> 10
    second = (row >> 6) & 15
    supplied = tuple((row >> shift) & 1 for shift in range(5, 0, -1))
    output = row & 1
    table.append(output == (first * second) >> output_bit & 1)

    low_first = first & 7
    low_second = second & 7
    low_total = sum(
      (
        ((low_first >> left) & 1) & ((low_second >> right) & 1)
      ) << (left + right)
      for left in range(3)
      for right in range(3)
      if left + right < 3
    )
    carry = low_total >> 3
    carry1 = carry >> 1 & 1
    expected = (
      carry & 1,
      ((low_first & 1) & (low_second >> 1 & 1)) ^ carry1,
      ((low_first & 1) & (low_second >> 2 & 1)) ^ carry1,
      (low_first >> 1 & 1) & (low_second >> 1 & 1),
      ((low_first >> 2 & 1) & (low_second & 1)) ^ carry1,
    )
    care.append(supplied == expected)
  return tuple(table), tuple(care)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--output-bit", type=int, choices=range(3, 8), required=True)
  parser.add_argument("--auxiliaries", type=int, choices=(0, 1), required=True)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--time-limit", type=float, default=1800)
  parser.add_argument("--iterations", type=int, default=500)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  table, care = mul4_streaming_output_bit_problem(args.output_bit)
  if args.auxiliaries == 0:
    result = synthesize_fixed_witness_qubo(
      table,
      14,
      (),
      care_mask=care,
      time_limit=args.time_limit,
      maximum_iterations=args.iterations,
      cut_batch_size=8192,
    )
  else:
    def report(event) -> None:
      print(json.dumps(event), flush=True)

    result = search_alternating_relation_qubo(
      table,
      14,
      1,
      care_mask=care,
      time_limit=args.time_limit,
      maximum_iterations=args.iterations,
      initial_rows=8192,
      separation_batch_size=8192,
      separation_rounds_per_iteration=2,
      perturb_groups=32,
      top_k=2,
      seed=args.seed,
      progress=report,
    )
  payload = {
    "format": "cryptoqubo.mul4-streaming-output-bit.v1",
    "output_bit": args.output_bit,
    "core_state_variables": 5,
    "fresh_auxiliaries": args.auxiliaries,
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
