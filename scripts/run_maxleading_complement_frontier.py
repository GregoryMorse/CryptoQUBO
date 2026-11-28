#!/usr/bin/env python3
"""Run bounded full complement searches over a maximal-leading-one family."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.probe_prime_maxleading_radix_cores import (
  maximal_leading_one_complete_bases,
  save,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--width", type=int, required=True)
  parser.add_argument("--workers", type=int, default=4)
  parser.add_argument("--threads-per-worker", type=int, default=4)
  parser.add_argument("--iterations", type=int, default=100000)
  parser.add_argument("--timeout", type=float, default=1800)
  parser.add_argument("--seed", type=int, default=41000)
  parser.add_argument("--memory-gb", type=float, default=8)
  parser.add_argument("--output-directory", type=Path, required=True)
  args = parser.parse_args()
  if args.workers < 1 or args.threads_per_worker < 1:
    parser.error("worker and thread counts must be positive")
  leading_ones, bases = maximal_leading_one_complete_bases(
    args.modulus, args.width
  )
  if not bases:
    parser.error("maximal-leading-one family is empty")
  args.output_directory.mkdir(parents=True, exist_ok=True)
  python = ROOT / ".venv" / "bin" / "python"
  if not python.exists():
    python = Path(sys.executable)
  environment = os.environ.copy()
  environment.update({
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
  })

  def run(item):
    index, basis = item
    checkpoint = args.output_directory / f"candidate{index:03d}.json"
    log = checkpoint.with_suffix(".log")
    command = [
      str(python), "scripts/search_complement_modular_qubo.py",
      str(args.modulus), "--target", "1",
      "--left-basis", ",".join(map(str, basis)),
      "--iterations", str(args.iterations),
      "--timeout", str(args.timeout),
      "--seed", str(args.seed + index),
      "--checkpoint", str(checkpoint), "--checkpoint-every", "1",
      "--theory-backend", "gurobi",
      "--exact-certificate-every", "100000",
      "--threads", str(args.threads_per_worker),
      "--soft-memory-limit-gb", str(args.memory_gb),
      "--progress-every", "25",
    ]
    with log.open("ab") as stream:
      completed = subprocess.run(
        command,
        cwd=ROOT,
        env=environment,
        stdout=stream,
        stderr=subprocess.STDOUT,
        check=False,
      )
    outcome = (
      json.loads(checkpoint.read_text(encoding="utf-8"))
      if checkpoint.exists() else {"status": "process_failure"}
    )
    return {
      "candidate": index,
      "basis": list(basis),
      "returncode": completed.returncode,
      "status": outcome.get("status"),
      "iterations": outcome.get("iterations"),
      "trade_clauses": outcome.get("trade_clauses"),
      "heuristic_clauses": outcome.get("heuristic_clauses"),
      "trade_kind_counts": outcome.get("trade_kind_counts", {}),
      "maximum_absolute_coefficient": max(
        map(abs, outcome.get("coefficients", ())), default=None
      ),
      "checkpoint": checkpoint.as_posix(),
    }

  manifest = args.output_directory / "manifest.json"
  records = []
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = {
      pool.submit(run, item): item for item in enumerate(bases)
    }
    for future in as_completed(futures):
      record = future.result()
      records.append(record)
      save(manifest, {
        "format": "cryptoqubo.maxleading-complement-frontier.v1",
        "modulus": args.modulus,
        "width": args.width,
        "leading_ones": leading_ones,
        "family_size": len(bases),
        "completed": sorted(records, key=lambda row: row["candidate"]),
      })
      print(json.dumps(record), flush=True)


if __name__ == "__main__":
  main()
