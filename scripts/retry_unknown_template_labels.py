#!/usr/bin/env python3
"""Retry only unknown fixed-template radix-label records with a larger budget."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_joint_maxq2_radix import atomic_json
from scripts.search_maxq2_template_radix_labels import solve_template


def solve(task: tuple[int, int, Path, float, Path]) -> dict:
  index, modulus, source_path, timeout, output_dir = task
  source = json.loads(source_path.read_text(encoding="utf-8"))
  result = solve_template(
    modulus, int(source["left_width"]), int(source["right_width"]),
    source["coefficients"], timeout=timeout, threads=1,
    seed=2026081700 + index, metadata=source.get("template", {}),
  )
  path = output_dir / f"candidate_{index:03d}.json"
  atomic_json(path, result)
  return {
    "index": index, "status": result["status"],
    "solver_status": result["solver_status"],
    "verified": result["verified"], "path": str(path),
    "left_basis": result["left_basis"],
    "right_basis": result["right_basis"],
    "elapsed_seconds": result["elapsed_seconds"],
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("summary", type=Path)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--workers", type=int, default=15)
  parser.add_argument("--output-dir", type=Path, required=True)
  args = parser.parse_args()
  summary = json.loads(args.summary.read_text(encoding="utf-8"))
  tasks = []
  for record in summary["records"]:
    if record["status"] != "unknown":
      continue
    tasks.append((
      int(record["index"]), int(summary["target_modulus"]),
      Path(record["path"]), args.timeout, args.output_dir,
    ))
  records = []
  with ProcessPoolExecutor(max_workers=args.workers) as pool:
    futures = [pool.submit(solve, task) for task in tasks]
    for future in as_completed(futures):
      record = future.result()
      records.append(record)
      print(json.dumps(record), flush=True)
  records.sort(key=lambda row: row["index"])
  payload = {
    "format": "cryptoqubo.template-label-retry.v1",
    "target_modulus": summary["target_modulus"],
    "candidate_count": len(tasks),
    "counts": {
      status: sum(row["status"] == status for row in records)
      for status in ("sat", "unsat", "unknown")
    },
    "records": records,
  }
  atomic_json(args.output_dir / "summary.json", payload)
  print(json.dumps(payload["counts"], indent=2))


if __name__ == "__main__":
  main()
