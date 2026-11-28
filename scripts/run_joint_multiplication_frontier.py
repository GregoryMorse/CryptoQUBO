#!/usr/bin/env python3
"""Run complete direct normalized MILPs for a ranked multiplication frontier."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def save(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def compact(values) -> str:
  return "-".join(map(str, values))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("ranking", type=Path)
  parser.add_argument("--first-maximum", type=int, required=True)
  parser.add_argument("--second-maximum", type=int, required=True)
  parser.add_argument("--limit", type=int, default=8)
  parser.add_argument("--workers", type=int, default=8)
  parser.add_argument("--threads-per-worker", type=int, default=12)
  parser.add_argument("--timeout", type=float, default=900)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=8)
  parser.add_argument(
    "--required-margin", type=float, default=1e-4,
    help="run the faster pure-feasibility model at this normalized margin",
  )
  parser.add_argument(
    "--include-source", action="store_true",
    help="also retry the ranking source codebook",
  )
  parser.add_argument("--seed", type=int, default=32001)
  parser.add_argument("--results", type=Path, required=True)
  args = parser.parse_args()
  ranking = json.loads(args.ranking.read_text(encoding="utf-8"))
  candidates = list(ranking.get("candidates", ())[:args.limit])
  source_path = Path(str(ranking["source"]).replace("\\", "/"))
  if not source_path.is_absolute():
    source_path = ROOT / source_path
  if args.include_source and source_path.exists():
    source = json.loads(source_path.read_text(encoding="utf-8"))
    candidates.append({
      "first_basis": source["first_basis"],
      "second_basis": source["second_basis"],
      "output_basis": source["output_basis"],
    })
  unique = []
  seen = set()
  for candidate in candidates:
    key = tuple(
      tuple(map(int, candidate[name]))
      for name in ("first_basis", "second_basis", "output_basis")
    )
    if key not in seen:
      seen.add(key)
      unique.append(key)
  args.results.mkdir(parents=True, exist_ok=True)
  python = ROOT / ".venv" / "bin" / "python"
  if not python.exists():
    python = Path(sys.executable)

  jobs = []
  for index, (first, second, output) in enumerate(unique):
    name = (
      f"rank{index + 1:02d}-l{compact(first)}-r{compact(second)}"
      f"-o{compact(output)}"
    )
    checkpoint = args.results / f"{name}.json"
    log = args.results / f"{name}.log"
    command = [
      str(python), "scripts/search_radix_multiplication_joint_milp.py",
      "--first-maximum", str(args.first_maximum),
      "--second-maximum", str(args.second_maximum),
      "--first-basis", ",".join(map(str, first)),
      "--second-basis", ",".join(map(str, second)),
      "--output-basis", ",".join(map(str, output)),
      "--timeout", str(args.timeout),
      "--threads", str(args.threads_per_worker),
      "--soft-memory-limit-gb", str(args.soft_memory_limit_gb),
      "--required-margin", str(args.required_margin),
      "--heuristics", "1.0",
      "--seed", str(args.seed + index),
      "--checkpoint", str(checkpoint),
    ]
    jobs.append((name, command, checkpoint, log))

  environment = os.environ.copy()
  environment.update({
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
  })

  def run(job):
    name, command, checkpoint, log = job
    if checkpoint.exists():
      payload = json.loads(checkpoint.read_text(encoding="utf-8"))
      if payload.get("status") in {"sat", "unsat"}:
        return name, 0, payload
    with log.open("ab") as stream:
      result = subprocess.run(
        command, cwd=ROOT, env=environment,
        stdout=stream, stderr=subprocess.STDOUT, check=False,
      )
    payload = (
      json.loads(checkpoint.read_text(encoding="utf-8"))
      if checkpoint.exists() else {"status": "process_failure"}
    )
    return name, result.returncode, payload

  records = []
  manifest = args.results / "manifest.json"
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = {pool.submit(run, job): job[0] for job in jobs}
    for future in as_completed(futures):
      name, returncode, payload = future.result()
      record = {
        "name": name,
        "returncode": returncode,
        "status": payload.get("status"),
        "normalized_margin": payload.get("normalized_margin"),
        "runtime": payload.get("runtime"),
        "nodes": payload.get("nodes"),
        "maximum_coefficient": max(
          (abs(int(value)) for value in payload.get("coefficients", ())),
          default=None,
        ),
      }
      records.append(record)
      print(json.dumps(record), flush=True)
      save(manifest, {
        "relation": "direct-joint-multiplication-frontier",
        "ranking": str(args.ranking),
        "jobs": len(jobs),
        "completed": sorted(records, key=lambda item: item["name"]),
      })


if __name__ == "__main__":
  main()
