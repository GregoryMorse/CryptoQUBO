#!/usr/bin/env python3
"""Complete unbounded zero-auxiliary census of scalar 4-input QUBO cells."""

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


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shard_count:
    parser.error("invalid shard index/count")

  # Output complementation is a safe exposed-coordinate gauge.  Retain the
  # canonical representative f(0000)=0, i.e. an even 16-bit truth code.
  codes = range(2 * args.shard_index, 1 << 16, 2 * args.shard_count)
  hits = []
  tested = 0
  started = time.monotonic()
  for code in codes:
    tested += 1
    truth_words = tuple((code >> word) & 1 for word in range(16))
    coefficients = exact_cell_separator(truth_words, 4, 1)
    if coefficients is None:
      continue
    verify_cell(truth_words, coefficients, 4, 1)
    hits.append({
      "truth_code": code, "coefficients": list(coefficients),
      "max_abs_coefficient": max(map(abs, coefficients)),
      "nnz": sum(value != 0 for value in coefficients),
    })
  payload = {
    "format": "cryptoqubo.scalar4-unbounded-cell-census.v1",
    "input_count": 4, "output_count": 1,
    "output_complement_canonical": True,
    "global_candidate_count": 1 << 15,
    "shard_index": args.shard_index, "shard_count": args.shard_count,
    "exact_codes_tested": tested, "sat_count": len(hits), "cells": hits,
    "elapsed_seconds": time.monotonic() - started,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "tested": tested, "sat": len(hits), "seconds": payload["elapsed_seconds"],
  }))


if __name__ == "__main__":
  main()
