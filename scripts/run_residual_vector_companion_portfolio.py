#!/usr/bin/env python3
"""Test composed two-output cells plus one arbitrary residual companion."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
SOLVER = ROOT / "scripts" / "synthesize_residual_cell_allsubs.py"


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("target", type=Path)
  parser.add_argument("manifest", type=Path)
  parser.add_argument("--limit", type=int, default=128)
  parser.add_argument(
    "--retry-status", action="append", default=[],
    help="Treat the manifest as an earlier portfolio summary and retry these statuses.",
  )
  parser.add_argument("--timeout", type=float, default=60.0)
  parser.add_argument("--solver-threads", type=int, default=1)
  parser.add_argument("--workers", type=int, default=32)
  parser.add_argument("--output-dir", type=Path, required=True)
  args = parser.parse_args()
  args.output_dir.mkdir(parents=True, exist_ok=True)

  source = json.loads(args.manifest.read_text(encoding="utf-8"))
  if args.retry_status:
    candidates = [
      record["candidate"] for record in source["results"]
      if record["status"] in set(args.retry_status)
    ][:args.limit]
  else:
    candidates = source["candidate_manifest"][:args.limit]

  def run(index: int, candidate: dict) -> dict:
    first, second = map(int, candidate["output_truth_codes"])
    output = args.output_dir / f"candidate_{index:04d}.json"
    log = args.output_dir / f"candidate_{index:04d}.log"
    command = [
      sys.executable, str(SOLVER), str(args.target),
      "--gauge-family", "affine-orbit", "--gauge-index", "0",
      "--companions", "3", "--known-truth-code", str(first),
      "--known-truth-code", str(second),
      "--timeout", str(args.timeout), "--threads", str(args.solver_threads),
      "--output", str(output),
    ]
    started = time.monotonic()
    with log.open("w", encoding="utf-8") as stream:
      completed = subprocess.run(
        command, stdout=stream, stderr=subprocess.STDOUT, check=False,
      )
    record = json.loads(output.read_text(encoding="utf-8")) if output.exists() else {}
    return {
      "index": index, "candidate": candidate,
      "status": record.get("status", "missing"),
      "solver": record.get("solver", {}),
      "elapsed_seconds": time.monotonic() - started,
      "returncode": completed.returncode,
      "output": str(output), "log": str(log),
    }

  started = time.monotonic()
  results = []
  with ThreadPoolExecutor(max_workers=args.workers) as executor:
    futures = {
      executor.submit(run, index, candidate): index
      for index, candidate in enumerate(candidates)
    }
    for future in as_completed(futures):
      result = future.result()
      results.append(result)
      print(json.dumps({
        "index": result["index"], "status": result["status"],
        "elapsed_seconds": result["elapsed_seconds"],
      }), flush=True)

  statuses = sorted({result["status"] for result in results})
  summary = {
    "format": "cryptoqubo.dyadic-residual-vector-companion-portfolio.v1",
    "target": str(args.target), "manifest": str(args.manifest),
    "candidate_count": len(candidates), "free_companions": 1,
    "total_companions": 3, "timeout_per_candidate": args.timeout,
    "solver_threads": args.solver_threads, "workers": args.workers,
    "elapsed_seconds": time.monotonic() - started,
    "status_counts": {
      status: sum(result["status"] == status for result in results)
      for status in statuses
    },
    "results": sorted(results, key=lambda result: result["index"]),
  }
  destination = args.output_dir / "summary.json"
  temporary = destination.with_suffix(".json.tmp")
  temporary.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
  temporary.replace(destination)
  print(json.dumps(summary["status_counts"], indent=2))


if __name__ == "__main__":
  main()
