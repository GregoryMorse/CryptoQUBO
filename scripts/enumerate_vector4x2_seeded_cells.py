#!/usr/bin/env python3
"""Enumerate 4-input/2-output cells with one scalar-exposable projection."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_joint_dyadic_vector_cell import (  # noqa: E402
  exact_cell_separator, verify_cell,
)


def _scalar_codes(catalog_dir: Path) -> tuple[int, ...]:
  codes = []
  for path in sorted(catalog_dir.glob("shard_*.json")):
    payload = json.loads(path.read_text(encoding="utf-8"))
    codes.extend(int(cell["truth_code"]) for cell in payload["cells"])
  return tuple(sorted(set(codes)))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--scalar4-catalog-dir", type=Path, required=True)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--maximum-tests", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shard_count:
    parser.error("invalid shard index/count")
  scalar_codes = _scalar_codes(args.scalar4_catalog_dir)
  if not scalar_codes:
    raise ValueError("empty scalar four-input catalog")

  # Both outputs are complement-canonical.  If the second projection is also
  # scalar-exposable, sort the pair to quotient output swap exactly.
  scalar_set = set(scalar_codes)
  tasks = []
  for first in scalar_codes:
    for second in range(0, 1 << 16, 2):
      if second in scalar_set and second < first:
        continue
      tasks.append((first, second))
  selected = tasks[args.shard_index::args.shard_count]
  if args.maximum_tests:
    selected = selected[:args.maximum_tests]

  hits = []
  started = time.monotonic()
  for position, (first, second) in enumerate(selected, 1):
    truth_words = tuple(
      ((first >> word) & 1) | (((second >> word) & 1) << 1)
      for word in range(16)
    )
    coefficients = exact_cell_separator(truth_words, 4, 2)
    if coefficients is None:
      continue
    verify_cell(truth_words, coefficients, 4, 2)
    hits.append({
      "output_truth_codes": [first, second],
      "coefficients": list(coefficients),
      "max_abs_coefficient": max(map(abs, coefficients)),
      "nnz": sum(value != 0 for value in coefficients),
    })
    if position % 10000 == 0:
      print(json.dumps({"processed": position, "sat": len(hits)}), flush=True)

  payload = {
    "format": "cryptoqubo.vector4x2-seeded-cell-census.v1",
    "input_count": 4, "output_count": 2,
    "first_projection_scalar_exposable": True,
    "scalar_projection_count": len(scalar_codes),
    "global_task_count": len(tasks), "shard_index": args.shard_index,
    "shard_count": args.shard_count, "exact_tasks_tested": len(selected),
    "sat_count": len(hits), "cells": hits,
    "elapsed_seconds": time.monotonic() - started,
    "scope_note": (
      "Complete only for vector cells having at least one independently "
      "zero-auxiliary quadratic scalar projection."
    ),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, separators=(",", ":")) + "\n",
                       encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "tested": len(selected), "sat": len(hits),
    "seconds": payload["elapsed_seconds"],
  }))


if __name__ == "__main__":
  main()
