#!/usr/bin/env python3
"""Run unrestricted one-shot feasibility on lineage-ranked radix pairs."""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.construct_leaf_gap_tree import atomic_json, one_shot_grouped_certificate


def solve(task):
  index, modulus, row, timeout, threads = task
  started = time.monotonic()
  certificate, report = one_shot_grouped_certificate(
    modulus, tuple(row["left_basis"]), tuple(row["right_basis"]),
    coefficient_bound=None, timeout=timeout, threads=threads,
  )
  return {
    "index": index, "modulus": modulus,
    "left_basis": row["left_basis"], "right_basis": row["right_basis"],
    "lineage_score": row["score"],
    "status": "sat" if certificate is not None else report["status"],
    "elapsed_seconds": time.monotonic() - started,
    "certificate": certificate, "solver_report": report,
  }


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--ranking", type=Path, required=True)
  parser.add_argument("--modulus", type=int, required=True)
  parser.add_argument("--limit", type=int, default=12)
  parser.add_argument("--timeout", type=float, default=60.0)
  parser.add_argument("--workers", type=int, default=4)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  ranking = json.loads(args.ranking.read_text(encoding="utf-8"))
  target = next(
    row for row in ranking["results"] if row["modulus"] == args.modulus
  )
  candidates = [
    row for row in target["top"]
    if not row["known_production_pair"]
    and row["attempt_status"] == "unknown"
  ][:args.limit]
  tasks = [
    (index, args.modulus, row, args.timeout, args.threads)
    for index, row in enumerate(candidates)
  ]
  records = []
  counts = Counter()
  started = time.monotonic()
  args.output.parent.mkdir(parents=True, exist_ok=True)
  with ProcessPoolExecutor(max_workers=args.workers) as executor:
    futures = [executor.submit(solve, task) for task in tasks]
    for future in as_completed(futures):
      row = future.result()
      records.append(row)
      counts[row["status"]] += 1
      atomic_json(args.output, {
        "format": "cryptoqubo.ranked-prime-lineage-feasibility.v1",
        "status": "running", "modulus": args.modulus,
        "candidate_count": len(tasks), "processed": len(records),
        "status_counts": dict(counts),
        "elapsed_seconds": time.monotonic() - started,
        "records": sorted(records, key=lambda item: item["index"]),
      })
  payload = json.loads(args.output.read_text(encoding="utf-8"))
  payload["status"] = "complete"
  atomic_json(args.output, payload)
  print(json.dumps({
    key: payload[key] for key in (
      "status", "modulus", "candidate_count", "processed",
      "status_counts", "elapsed_seconds",
    )
  }, indent=2))


if __name__ == "__main__":
  main()
