#!/usr/bin/env python3
"""Merge and audit checkpointed p=23 repeated-radix census shards."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.scan_p23_maxq2_quotient import (
  DECIDED_STATUSES,
  atomic_json,
  checkpoint_index,
  read_jsonl,
)
from scripts.scan_p23_repeated_radix_sector import build_sector_candidates


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("root", type=Path)
  parser.add_argument("--sector", choices=("both", "either"), default="either")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  candidates, metadata = build_sector_candidates(args.sector)
  expected = {row["identity"] for row in candidates}
  records = []
  sources = []
  for path in sorted(args.root.glob("shard_*\\census.jsonl")):
    shard_records = read_jsonl(path)
    records.extend(shard_records)
    sources.append({"path": str(path), "records": len(shard_records)})
  unique = checkpoint_index(records)
  unexpected = sorted(set(unique) - expected)
  missing = sorted(expected - set(unique))
  if unexpected:
    raise RuntimeError(f"found {len(unexpected)} records outside expected sector")
  counts = Counter(row.get("status", "unknown") for row in unique.values())
  payload = {
    "format": "cryptoqubo.p23-maxq2-repeated-radix-merged.v1",
    **metadata,
    "processed_unique": len(unique),
    "coverage_fraction": len(unique) / len(expected) if expected else 1.0,
    "status_counts": dict(sorted(counts.items())),
    "exact_decisions": sum(counts[name] for name in DECIDED_STATUSES),
    "unknown": sum(
      count for name, count in counts.items() if name not in DECIDED_STATUSES
    ),
    "verified_sat": sum(
      row.get("status") == "sat" and row.get("verified", False)
      for row in unique.values()
    ),
    "missing_identity_count": len(missing),
    "missing_identities": missing,
    "sources": sources,
  }
  output = args.output or args.root / "merged_summary.json"
  atomic_json(output, payload)
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
