#!/usr/bin/env python3
"""Relabel every coordinate partition of the p23 Q2 auxiliary template."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_maxq2_template_radix_labels import (
  energy_support,
  join_coefficients,
  permute_coefficients,
  solve_template,
)


def flatten_one_auxiliary_coefficients(
    coefficients: tuple[int, ...], original_width: int,
) -> tuple[int, ...]:
  """Convert CryptoQUBO's (original, one-aux) order to flat QUBO order."""
  coefficients = tuple(map(int, coefficients))
  original_pairs = original_width * (original_width - 1) // 2
  expected = original_width + original_pairs + original_width + 1 + 1
  if len(coefficients) != expected:
    raise ValueError(f"expected {expected} one-auxiliary coefficients")
  cursor = 0
  original_linear = coefficients[cursor:cursor + original_width]
  cursor += original_width
  pairs = {}
  for first in range(original_width):
    for second in range(first + 1, original_width):
      pairs[first, second] = coefficients[cursor]
      cursor += 1
  for original in range(original_width):
    pairs[original, original_width] = coefficients[cursor]
    cursor += 1
  auxiliary_linear = coefficients[cursor]
  constant = coefficients[cursor + 1]
  return join_coefficients(
    (*original_linear, auxiliary_linear), pairs, constant
  )


def partitions(width: int):
  coordinates = tuple(range(width))
  for left_width in range(5, width // 2 + 1):
    right_width = width - left_width
    if right_width < 5:
      continue
    for left in itertools.combinations(coordinates, left_width):
      left_set = set(left)
      right = tuple(index for index in coordinates if index not in left_set)
      yield left, right


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("input", type=Path)
  parser.add_argument("--shards", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--timeout", type=float, default=3.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--stop-file", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shards:
    parser.error("invalid shard index")
  source = json.loads(args.input.read_text(encoding="utf-8"))
  coefficients = flatten_one_auxiliary_coefficients(
    tuple(map(int, source["coefficients"])), int(source["radix_variables"])
  )
  width = int(source["total_variables"])
  all_partitions = tuple(partitions(width))
  args.output.parent.mkdir(parents=True, exist_ok=True)
  counts = {"prefilter_unsat": 0, "unsat": 0, "unknown": 0, "sat": 0}
  started = time.monotonic()
  with args.output.open("w", encoding="utf-8") as stream:
    for index, (left, right) in enumerate(all_partitions):
      if index % args.shards != args.shard_index:
        continue
      if args.stop_file is not None and args.stop_file.exists():
        break
      permutation = (*left, *right)
      permuted = permute_coefficients(coefficients, permutation)
      left_width = len(left)
      right_width = len(right)
      zeros, _minimum, _maximum = energy_support(
        permuted, left_width, right_width
      )
      if (
          len({u for u, _v in zeros}) < 22
          or len({v for _u, v in zeros}) < 22
      ):
        status = "prefilter_unsat"
        payload = {
          "status": status,
          "partition_index": index,
          "left_coordinates": list(left),
          "right_coordinates": list(right),
          "left_width": left_width,
          "right_width": right_width,
          "zero_support_size": len(zeros),
        }
      else:
        payload = solve_template(
          23, left_width, right_width, permuted,
          timeout=args.timeout, threads=args.threads,
          seed=20260813 + index,
          metadata={
            "source": str(args.input),
            "partition_index": index,
            "left_coordinates": list(left),
            "right_coordinates": list(right),
          },
        )
        payload["partition_index"] = index
        payload["left_coordinates"] = list(left)
        payload["right_coordinates"] = list(right)
        status = payload["status"]
      counts[status] = counts.get(status, 0) + 1
      stream.write(json.dumps(payload, separators=(",", ":")) + "\n")
      stream.flush()
      if status == "sat":
        if args.stop_file is not None:
          try:
            args.stop_file.parent.mkdir(parents=True, exist_ok=True)
            args.stop_file.write_text(
              json.dumps(payload, indent=2) + "\n", encoding="utf-8"
            )
          except OSError:
            pass
        print(json.dumps(payload, indent=2), flush=True)
        break
  print(json.dumps({
    "shard_index": args.shard_index,
    "shards": args.shards,
    "partition_count": len(all_partitions),
    "counts": counts,
    "elapsed_seconds": time.monotonic() - started,
  }), flush=True)


if __name__ == "__main__":
  main()
