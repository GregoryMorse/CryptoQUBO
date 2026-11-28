#!/usr/bin/env python3
"""Summarize durable affine-offset scan shards."""

import argparse
from collections import Counter
import json
from pathlib import Path


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("root", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  rows = []
  for path in sorted(args.root.glob("worker_*.jsonl")):
    rows.extend(
      json.loads(line) for line in path.read_text(encoding="utf-8").splitlines()
      if line.strip()
    )
  payload = {
    "format": "cryptoqubo.affine-offset-scan-summary.v1",
    "rows": len(rows),
    "statuses": dict(Counter(row["status"] for row in rows)),
    "verified_sat": sum(bool(row["verified"]) for row in rows),
    "solver_seconds": sum(float(row["seconds"]) for row in rows),
    "maximum_chart_seconds": max(
      (float(row["seconds"]) for row in rows), default=0.0,
    ),
    "sat_records": [row for row in rows if row["verified"]],
  }
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({key: payload[key] for key in (
    "rows", "statuses", "verified_sat", "solver_seconds",
    "maximum_chart_seconds",
  )}))


if __name__ == "__main__":
  main()
