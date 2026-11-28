#!/usr/bin/env python3
"""Summarize bounded fixed-codebook exactification results by candidate."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import re


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--directory", type=Path, required=True)
  parser.add_argument("--prefix", required=True)
  parser.add_argument("--expected", type=int)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  pattern = re.compile(
    rf"^{re.escape(args.prefix)}(?P<index>\d+)_exact_"
    r"(?P<formulation>ilp|eager)_(?P<date>\d+)\.json$"
  )
  candidates: dict[int, dict] = {}
  for path in sorted(args.directory.glob(f"{args.prefix}*_exact_*.json")):
    match = pattern.match(path.name)
    if match is None:
      continue
    payload = json.loads(path.read_text(encoding="utf-8"))
    index = int(match.group("index"))
    formulation = match.group("formulation")
    candidates.setdefault(index, {"candidate": index})[formulation] = {
      "status": payload.get("status", "unknown"),
      "attempts": payload.get("attempts", []),
      "coefficient_count": len(payload.get("coefficients", [])),
      "path": str(path),
    }

  final_counts = Counter()
  for record in candidates.values():
    statuses = {
      value["status"] for key, value in record.items()
      if key in {"ilp", "eager"}
    }
    if "sat" in statuses:
      classification = "sat"
    elif "unsat" in statuses:
      classification = "bounded_unsat"
    elif "timeout" in statuses:
      classification = "timeout"
    else:
      classification = "unknown"
    record["classification"] = classification
    final_counts[classification] += 1

  tested = len(candidates)
  expected = args.expected
  payload = {
    "format": "cryptoqubo.fixed-modular-exactification-summary.v1",
    "prefix": args.prefix,
    "expected_candidates": expected,
    "tested_candidates": tested,
    "untested_candidates": None if expected is None else expected - tested,
    "classification_counts": dict(sorted(final_counts.items())),
    "candidates": [candidates[index] for index in sorted(candidates)],
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    "output": str(args.output),
    "tested": tested,
    "counts": payload["classification_counts"],
  }))


if __name__ == "__main__":
  main()
