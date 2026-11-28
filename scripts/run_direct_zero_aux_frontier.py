#!/usr/bin/env python3
"""Run short exact zero-auxiliary direct-ILP attempts over ranked radices."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--ranking", type=Path, required=True)
  parser.add_argument("--limit", type=int, default=256)
  parser.add_argument("--source-modulus", type=int, default=67)
  parser.add_argument("--source-target", type=int, default=1)
  parser.add_argument("--coefficient-bound", type=int, default=8192)
  parser.add_argument("--workers", type=int, default=8)
  parser.add_argument("--threads-per-worker", type=int, default=4)
  parser.add_argument("--timeout", type=float, default=60.0)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=12.0)
  parser.add_argument(
    "--selector-formulation",
    choices=("indicator", "big-m", "mobius-energy"),
    default="indicator",
  )
  parser.add_argument("--continuous-coefficients", action="store_true")
  parser.add_argument(
    "--grouped-discovery",
    action="store_true",
    help=(
      "use the fast sufficient grouped model; negative outcomes are "
      "discovery failures, not infeasibility proofs"
    ),
  )
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output-directory", type=Path, required=True)
  args = parser.parse_args()
  if args.workers < 1 or args.threads_per_worker < 1:
    parser.error("worker and thread counts must be positive")
  if args.limit < 1:
    parser.error("limit must be positive")

  ranking_path = (
    args.ranking if args.ranking.is_absolute() else ROOT / args.ranking
  )
  ranking = json.loads(ranking_path.read_text(encoding="utf-8"))
  bases = [
    tuple(map(int, record["basis"]))
    for record in ranking["radices"][:args.limit]
  ]
  output_directory = (
    args.output_directory
    if args.output_directory.is_absolute()
    else ROOT / args.output_directory
  )
  output_directory.mkdir(parents=True, exist_ok=True)

  def run(job):
    number, basis = job
    output = output_directory / (
      f"n{args.modulus}-k{args.target}-b{number:04d}"
      f"-s{args.seed + number}.json"
    )
    if output.exists():
      try:
        existing = json.loads(output.read_text(encoding="utf-8"))
        if existing.get("status") in {
            "sat", "feasible_timeout", "unsat", "unsat_within_bound",
            "timeout", "not_found"
        }:
          return output, existing.get("status"), "existing"
      except (OSError, json.JSONDecodeError):
        pass
    command = [
      sys.executable,
      str(ROOT / "scripts" / "search_direct_zero_aux_modular_qubo.py"),
      str(args.modulus),
      "--target", str(args.target),
      "--left-basis", ",".join(map(str, basis)),
      "--source-modulus", str(args.source_modulus),
      "--source-target", str(args.source_target),
      "--coefficient-bound", str(args.coefficient_bound),
      "--selector-formulation", args.selector_formulation,
      "--timeout", str(args.timeout),
      "--threads", str(args.threads_per_worker),
      "--soft-memory-limit-gb", str(args.soft_memory_limit_gb),
      "--seed", str(args.seed + number),
      "--output", str(output),
    ]
    if args.continuous_coefficients:
      command.append("--continuous-coefficients")
    if args.grouped_discovery:
      command.append("--grouped-discovery")
    completed = subprocess.run(
      command, cwd=ROOT, text=True, capture_output=True
    )
    status = "process_failure"
    if output.exists():
      try:
        status = json.loads(
          output.read_text(encoding="utf-8")
        ).get("status", status)
      except (OSError, json.JSONDecodeError):
        pass
    return output, status, (
      completed.stdout.strip() or completed.stderr.strip()
    )

  records = []
  with ThreadPoolExecutor(max_workers=args.workers) as executor:
    futures = {
      executor.submit(run, job): job for job in enumerate(bases)
    }
    for future in as_completed(futures):
      output, status, detail = future.result()
      record = {
        "output": output.relative_to(ROOT).as_posix(),
        "status": status,
        "detail": detail,
      }
      records.append(record)
      (output_directory / "manifest.json").write_text(
        json.dumps({
          "modulus": args.modulus,
          "target": args.target,
          "source_modulus": args.source_modulus,
          "jobs": len(bases),
          "completed": sorted(records, key=lambda item: item["output"]),
        }, indent=2) + "\n",
        encoding="utf-8",
      )
      print(json.dumps(record), flush=True)


if __name__ == "__main__":
  main()
