#!/usr/bin/env python3
"""Run fixed-radix IIS/Benders on unknown records from a max-Q2 polish pool."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys


def solve(task: tuple[int, Path, Path, float]) -> dict:
  index, source_path, output_dir, wall_time = task
  source = json.loads(source_path.read_text(encoding="utf-8"))
  output = output_dir / "results" / f"candidate_{index}.json"
  log = output_dir / "logs" / f"candidate_{index}.log"
  output.parent.mkdir(parents=True, exist_ok=True)
  log.parent.mkdir(parents=True, exist_ok=True)
  command = [
    sys.executable, "scripts/search_fixed_radix_forest_benders.py",
    "--modulus", str(source["modulus"]),
    "--left-basis", ",".join(map(str, source["left_basis"])),
    "--right-basis", ",".join(map(str, source["right_basis"])),
    "--coefficient-bound", "2", "--wall-time", str(wall_time),
    "--subproblem-timeout", "5", "--max-iterations", "100000",
    "--output", str(output),
  ]
  with log.open("w", encoding="utf-8") as stream:
    completed = subprocess.run(
      command, stdout=stream, stderr=subprocess.STDOUT,
      timeout=wall_time + 60, check=False,
    )
  result = json.loads(output.read_text(encoding="utf-8")) if output.exists() else {}
  return {
    "index": index, "return_code": completed.returncode,
    "status": result.get("status", "unknown"),
    "verified": bool(result.get("verified")), "output": str(output),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("polish_summary", type=Path)
  parser.add_argument("--output-dir", type=Path, required=True)
  parser.add_argument("--workers", type=int, default=24)
  parser.add_argument("--wall-time", type=float, default=180.0)
  args = parser.parse_args()
  summary = json.loads(args.polish_summary.read_text(encoding="utf-8"))
  polish_root = args.polish_summary.parent
  tasks = []
  for record in summary["records"]:
    if record["status"] != "unknown":
      continue
    index = int(record["index"])
    source = polish_root / "sources" / f"candidate_{index}.json"
    tasks.append((index, source, args.output_dir, args.wall_time))
  records = []
  with ProcessPoolExecutor(max_workers=args.workers) as pool:
    futures = [pool.submit(solve, task) for task in tasks]
    for future in as_completed(futures):
      record = future.result()
      records.append(record)
      print(json.dumps(record), flush=True)
  records.sort(key=lambda row: row["index"])
  payload = {
    "format": "cryptoqubo.unknown-polish-benders.v1",
    "candidate_count": len(tasks),
    "counts": {
      status: sum(row["status"] == status for row in records)
      for status in ("sat", "unsat", "wall_time", "unknown")
    },
    "records": records,
  }
  args.output_dir.mkdir(parents=True, exist_ok=True)
  temporary = args.output_dir / "summary.json.tmp"
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output_dir / "summary.json")
  print(json.dumps(payload["counts"], indent=2))


if __name__ == "__main__":
  main()
