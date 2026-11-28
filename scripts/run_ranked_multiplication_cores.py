#!/usr/bin/env python3
"""Run exact semantic-core CEGAR probes from a capacity-ranking shortlist."""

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


def compact(basis) -> str:
  return "-".join(map(str, basis))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("ranking", type=Path)
  parser.add_argument("--first-maximum", type=int, required=True)
  parser.add_argument("--second-maximum", type=int, required=True)
  parser.add_argument("--limit", type=int, default=8)
  parser.add_argument("--conflict-pairs", type=int, default=12)
  parser.add_argument("--workers", type=int, default=4)
  parser.add_argument("--threads-per-worker", type=int, default=4)
  parser.add_argument("--timeout", type=float, default=600)
  parser.add_argument("--iterations", type=int, default=100000)
  parser.add_argument("--seed", type=int, default=24001)
  parser.add_argument("--results", type=Path, required=True)
  args = parser.parse_args()
  ranking = json.loads(args.ranking.read_text(encoding="utf-8"))
  candidates = ranking.get("candidates", ())[:args.limit]
  if not candidates:
    parser.error("ranking contains no candidates")
  conflict_pairs = [
    tuple(map(int, item["pair"]))
    for item in ranking.get("conflict_incidence", ())[:args.conflict_pairs]
  ]
  diagonal = [
    (value, value)
    for value in range(min(args.first_maximum, args.second_maximum) + 1)
  ]
  active = tuple(sorted(set((*diagonal, *conflict_pairs))))
  args.results.mkdir(parents=True, exist_ok=True)
  python = ROOT / ".venv" / "bin" / "python"
  if not python.exists():
    python = Path(sys.executable)

  jobs = []
  for index, candidate in enumerate(candidates):
    first = tuple(map(int, candidate["first_basis"]))
    second = tuple(map(int, candidate["second_basis"]))
    output = tuple(map(int, candidate["output_basis"]))
    name = (
      f"rank{index + 1:02d}-l{compact(first)}-r{compact(second)}"
      f"-o{compact(output)}"
    )
    checkpoint = args.results / f"{name}.json"
    log = args.results / f"{name}.log"
    command = [
      str(python),
      "scripts/search_radix_multiplication_codebook_cegar.py",
      "--first-maximum", str(args.first_maximum),
      "--second-maximum", str(args.second_maximum),
      "--first-basis", ",".join(map(str, first)),
      "--second-basis", ",".join(map(str, second)),
      "--output-basis", ",".join(map(str, output)),
      "--auxiliary-bits", "0",
      "--semantic-pairs", ",".join(f"{x}:{y}" for x, y in active),
      "--iterations", str(args.iterations),
      "--timeout", str(args.timeout),
      "--seed", str(args.seed + index),
      "--theory-backend", "gurobi",
      "--threads", str(args.threads_per_worker),
      "--soft-memory-limit-gb", "5",
      "--shrink-farkas-every", "4",
      "--checkpoint", str(checkpoint),
      "--checkpoint-every", "25",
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
      if payload.get("status") in {"sat", "unsat", "core_sat", "core_unsat"}:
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
        "active_fibers": len(active),
        "closure_fibers": payload.get("closure_size", 0),
        "iterations": payload.get("iterations", 0),
        "maximum_coefficient": max(
          (abs(int(value)) for value in payload.get("coefficients", ())),
          default=None,
        ),
      }
      records.append(record)
      print(json.dumps(record), flush=True)
      save(manifest, {
        "relation": "ranked-multiplication-semantic-core-campaign",
        "ranking": str(args.ranking),
        "active_pairs": [list(pair) for pair in active],
        "jobs": len(jobs),
        "completed": sorted(records, key=lambda item: item["name"]),
      })


if __name__ == "__main__":
  main()
