#!/usr/bin/env python3
"""Retry only unresolved partitions from a p=23 fixed-Q relabeling run."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_maxq2_template_radix_labels import (
  permute_coefficients,
  solve_template,
)
from scripts.search_p23_q2_template_partitions import (
  flatten_one_auxiliary_coefficients,
  partitions,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("input", type=Path)
  parser.add_argument("results_root", type=Path)
  parser.add_argument("--shards", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--timeout", type=float, default=60.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  unknown = set()
  for path in args.results_root.glob("lanes/*.jsonl"):
    for line in path.read_text(encoding="utf-8").splitlines():
      record = json.loads(line)
      if record.get("status") == "unknown":
        unknown.add(int(record["partition_index"]))
  source = json.loads(args.input.read_text(encoding="utf-8"))
  coefficients = flatten_one_auxiliary_coefficients(
    tuple(source["coefficients"]), int(source["radix_variables"])
  )
  selected = [
    (index, split) for index, split in enumerate(partitions(13))
    if index in unknown
  ]
  args.output.parent.mkdir(parents=True, exist_ok=True)
  with args.output.open("w", encoding="utf-8") as stream:
    for position, (index, (left, right)) in enumerate(selected):
      if position % args.shards != args.shard_index:
        continue
      permutation = (*left, *right)
      payload = solve_template(
        23, len(left), len(right),
        permute_coefficients(coefficients, permutation),
        timeout=args.timeout, threads=args.threads,
        seed=20260813 + index,
        metadata={
          "source": str(args.input), "retry": True,
          "partition_index": index,
          "left_coordinates": list(left),
          "right_coordinates": list(right),
        },
      )
      payload.update({
        "partition_index": index,
        "left_coordinates": list(left),
        "right_coordinates": list(right),
      })
      stream.write(json.dumps(payload, separators=(",", ":")) + "\n")
      stream.flush()


if __name__ == "__main__":
  main()
