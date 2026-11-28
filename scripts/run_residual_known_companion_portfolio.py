#!/usr/bin/env python3
"""Run bounded structural-seed portfolios for the dyadic residual cell."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import itertools
import json
from pathlib import Path
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))
SOLVER = ROOT / "scripts" / "synthesize_residual_cell_allsubs.py"
from scripts.synthesize_residual_cell_allsubs import STRUCTURED_SIGNALS  # noqa: E402


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("target", type=Path)
  parser.add_argument("--known-count", type=int, choices=(1, 2), required=True)
  parser.add_argument("--timeout", type=float, default=180.0)
  parser.add_argument("--solver-threads", type=int, default=4)
  parser.add_argument("--workers", type=int, default=12)
  parser.add_argument("--output-dir", type=Path, required=True)
  args = parser.parse_args()
  args.output_dir.mkdir(parents=True, exist_ok=True)

  known_sets = tuple(itertools.combinations(STRUCTURED_SIGNALS, args.known_count))
  total_companions = args.known_count + 1

  def run(known: tuple[str, ...]) -> dict:
    stem = "__".join(known)
    output = args.output_dir / f"{stem}.json"
    log = args.output_dir / f"{stem}.log"
    command = [
      sys.executable, str(SOLVER), str(args.target),
      "--gauge-family", "affine-orbit", "--gauge-index", "0",
      "--companions", str(total_companions),
      "--timeout", str(args.timeout), "--threads", str(args.solver_threads),
      "--output", str(output),
    ]
    for name in known:
      command.extend(("--known-signal", name))
    started = time.monotonic()
    with log.open("w", encoding="utf-8") as stream:
      completed = subprocess.run(
        command, stdout=stream, stderr=subprocess.STDOUT, check=False,
      )
    record = json.loads(output.read_text(encoding="utf-8")) if output.exists() else {}
    return {
      "known_signals": list(known),
      "returncode": completed.returncode,
      "elapsed_seconds": time.monotonic() - started,
      "status": record.get("status", "missing"),
      "output": str(output),
      "log": str(log),
    }

  started = time.monotonic()
  results = []
  with ThreadPoolExecutor(max_workers=args.workers) as executor:
    futures = {executor.submit(run, known): known for known in known_sets}
    for future in as_completed(futures):
      result = future.result()
      results.append(result)
      print(json.dumps(result), flush=True)

  summary = {
    "format": "cryptoqubo.dyadic-residual-known-companion-portfolio.v1",
    "target": str(args.target),
    "known_count": args.known_count,
    "free_companions": 1,
    "task_count": len(known_sets),
    "timeout_per_task": args.timeout,
    "solver_threads": args.solver_threads,
    "workers": args.workers,
    "elapsed_seconds": time.monotonic() - started,
    "status_counts": {
      status: sum(result["status"] == status for result in results)
      for status in sorted({result["status"] for result in results})
    },
    "results": sorted(results, key=lambda result: result["known_signals"]),
  }
  destination = args.output_dir / "summary.json"
  temporary = destination.with_suffix(".json.tmp")
  temporary.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
  temporary.replace(destination)
  print(json.dumps(summary["status_counts"], indent=2))


if __name__ == "__main__":
  main()
