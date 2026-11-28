#!/usr/bin/env python3
"""Run a bounded parallel frontier of fixed-codebook two-auxiliary searches."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def parse_basis(text: str) -> tuple[int, ...]:
  result = tuple(int(value) for value in text.split(",") if value)
  if not result:
    raise argparse.ArgumentTypeError("basis cannot be empty")
  return result


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument(
    "--basis",
    type=parse_basis,
    action="append",
    required=True,
    help="repeat for each symmetric radix",
  )
  parser.add_argument("--source-modulus", type=int, default=67)
  parser.add_argument("--source-target", type=int, default=1)
  parser.add_argument("--choice-ranks", type=int, default=1)
  parser.add_argument("--workers", type=int, default=4)
  parser.add_argument("--threads-per-worker", type=int, default=6)
  parser.add_argument("--timeout", type=float, default=14400.0)
  parser.add_argument("--recovery-timeout", type=float, default=900.0)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output-directory", type=Path, required=True)
  args = parser.parse_args()
  if args.workers < 1 or args.threads_per_worker < 1:
    parser.error("worker and thread counts must be positive")
  if args.choice_ranks < 1:
    parser.error("choice-ranks must be positive")

  output_directory = (
    args.output_directory
    if args.output_directory.is_absolute()
    else ROOT / args.output_directory
  )
  output_directory.mkdir(parents=True, exist_ok=True)
  jobs = [
    (number, basis, choice_rank)
    for number, basis in enumerate(args.basis)
    for choice_rank in range(args.choice_ranks)
  ]

  def run(job):
    number, basis, choice_rank = job
    output = output_directory / (
      f"n{args.modulus}-k{args.target}-b{number:02d}"
      f"-r{choice_rank}-s{args.seed + number * 101 + choice_rank}.json"
    )
    if output.exists():
      try:
        existing = json.loads(output.read_text(encoding="utf-8"))
        if existing.get("status") in {
            "sat", "unsat", "integer_recovery_timeout"
        }:
          return output, existing.get("status"), "existing"
      except (OSError, json.JSONDecodeError):
        pass
    command = [
      sys.executable,
      str(ROOT / "scripts" / "search_fixed_codebook_two_aux.py"),
      str(args.modulus),
      "--target", str(args.target),
      "--left-basis", ",".join(map(str, basis)),
      "--source-modulus", str(args.source_modulus),
      "--source-target", str(args.source_target),
      "--choice-rank", str(choice_rank),
      "--timeout", str(args.timeout),
      "--recovery-timeout", str(args.recovery_timeout),
      "--threads", str(args.threads_per_worker),
      "--seed", str(args.seed + number * 101 + choice_rank),
      "--output", str(output),
    ]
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
    futures = {executor.submit(run, job): job for job in jobs}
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
          "jobs": len(jobs),
          "completed": sorted(records, key=lambda item: item["output"]),
        }, indent=2) + "\n",
        encoding="utf-8",
      )
      print(json.dumps(record), flush=True)


if __name__ == "__main__":
  main()
