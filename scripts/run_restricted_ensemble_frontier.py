#!/usr/bin/env python3
"""Run exact aux=0 ensemble-restricted searches over ranked radices."""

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
  parser.add_argument("--limit", type=int, default=64)
  parser.add_argument("--source-moduli", default="67,59,61")
  parser.add_argument("--source-target", type=int, default=1)
  parser.add_argument("--fixed-source-index", type=int)
  parser.add_argument("--top-k", type=int, default=16)
  parser.add_argument(
    "--backend",
    choices=("direct", "normalized"),
    default="direct",
  )
  parser.add_argument(
    "--selector-formulation",
    choices=("indicator", "big-m"),
    default="indicator",
  )
  parser.add_argument("--initial-global-rows", type=int, default=4096)
  parser.add_argument("--coefficient-bound", type=int, default=8192)
  parser.add_argument("--workers", type=int, default=8)
  parser.add_argument("--threads-per-worker", type=int, default=2)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=8.0)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output-directory", type=Path, required=True)
  args = parser.parse_args()
  if args.limit < 1 or args.top_k < 1:
    parser.error("limit and top-k must be positive")
  if args.workers < 1 or args.threads_per_worker < 1:
    parser.error("worker and thread counts must be positive")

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
      f"-top{args.top_k}-s{args.seed + number}.json"
    )
    if output.exists():
      try:
        existing = json.loads(output.read_text(encoding="utf-8"))
        status = str(existing.get("status", ""))
        if (
            status in {"sat", "unsat", "unsat_within_bound", "timeout"}
            or status.startswith("feasible_")
        ):
          return output, status, "existing"
      except (OSError, json.JSONDecodeError):
        pass
    command = [
      sys.executable,
      str(
        ROOT / "scripts" / "search_restricted_ensemble_modular_qubo.py"
      ),
      str(args.modulus),
      "--target", str(args.target),
      "--left-basis", ",".join(map(str, basis)),
      "--source-moduli", args.source_moduli,
      "--source-target", str(args.source_target),
      "--top-k", str(args.top_k),
      "--backend", args.backend,
      "--selector-formulation", args.selector_formulation,
      "--initial-global-rows", str(args.initial_global_rows),
      "--coefficient-bound", str(args.coefficient_bound),
      "--timeout", str(args.timeout),
      "--threads", str(args.threads_per_worker),
      "--soft-memory-limit-gb", str(args.soft_memory_limit_gb),
      "--seed", str(args.seed + number),
      "--output", str(output),
    ]
    if args.fixed_source_index is not None:
      command.extend([
        "--fixed-source-index", str(args.fixed_source_index)
      ])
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
          "search": "restricted-ensemble-zero-auxiliary-frontier",
          "modulus": args.modulus,
          "target": args.target,
          "source_moduli": args.source_moduli,
          "fixed_source_index": args.fixed_source_index,
          "top_k": args.top_k,
          "backend": args.backend,
          "selector_formulation": args.selector_formulation,
          "jobs": len(bases),
          "completed": sorted(
            records, key=lambda item: item["output"]
          ),
        }, indent=2) + "\n",
        encoding="utf-8",
      )
      print(json.dumps(record), flush=True)


if __name__ == "__main__":
  main()
