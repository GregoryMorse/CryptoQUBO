#!/usr/bin/env python3
"""Breadth-first pivot after the concentrated focused round stalled."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
import json
import os
from pathlib import Path
import shutil
import subprocess


ROOT = Path(__file__).resolve().parents[1]
PYTHON = ROOT / ".venv" / "bin" / "python"
RESEARCH = ROOT / "research_results" / "fixed_modular_qubo"
RESULTS = RESEARCH / "breadth_pivot_20260726"


@dataclass(frozen=True)
class Job:
  name: str
  command: tuple[str, ...]
  checkpoint: Path


def prime_job(
    name: str,
    modulus: int,
    basis: tuple[int, ...],
    seed: int,
    seconds: int,
) -> Job:
  checkpoint = RESULTS / f"{name}.json"
  return Job(name, (
    str(PYTHON),
    "scripts/search_complement_modular_qubo.py",
    str(modulus),
    "--left-basis", ",".join(map(str, basis)),
    "--right-basis", ",".join(map(str, basis)),
    "--iterations", "1000000",
    "--timeout", str(seconds),
    "--seed", str(seed),
    "--master", "sat",
    "--theory-backend", "gurobi",
    "--threads", "2",
    "--soft-memory-limit-gb", "10",
    "--theory-initial-rows", "256",
    "--theory-separation-batch", "32",
    "--shrink-farkas-every", "50",
    "--exact-certificate-every", "50",
    "--progress-every", "10",
    "--checkpoint-every", "100",
    "--checkpoint", str(checkpoint),
  ), checkpoint)


def square_job(
    name: str,
    modulus: int,
    input_basis: tuple[int, ...],
    output_basis: tuple[int, ...],
    auxiliary_bits: int,
    seed: int,
    seconds: int,
) -> Job:
  checkpoint = RESULTS / f"{name}.json"
  return Job(name, (
    str(PYTHON),
    "scripts/search_modular_square_codebook_cegar.py",
    str(modulus),
    "--input-basis", ",".join(map(str, input_basis)),
    "--output-basis", ",".join(map(str, output_basis)),
    "--auxiliary-bits", str(auxiliary_bits),
    "--iterations", "1000000",
    "--timeout", str(seconds),
    "--seed", str(seed),
    "--theory-backend", "gurobi",
    "--threads", "2",
    "--soft-memory-limit-gb", "6",
    "--shrink-farkas-every", "10",
    "--checkpoint", str(checkpoint),
    "--checkpoint-every", "100",
  ), checkpoint)


def jobs(seconds: int) -> list[Job]:
  prime_radices = {
    71: (
      (1, 1, 1, 1, 1, 1, 5, 10, 20, 30),
      (1, 1, 1, 1, 1, 1, 5, 9, 20, 31),
      (1, 1, 1, 1, 1, 1, 5, 9, 16, 35),
      (1, 1, 1, 1, 1, 1, 5, 9, 18, 33),
    ),
    73: (
      (1, 1, 1, 1, 1, 1, 4, 9, 18, 36),
      (1, 1, 1, 1, 1, 1, 5, 10, 16, 36),
      (1, 1, 1, 1, 1, 1, 5, 11, 15, 36),
      (1, 1, 1, 1, 1, 1, 5, 10, 17, 35),
    ),
  }
  result = [
    prime_job(
      f"p{prime}-w10-r{rank}",
      prime,
      basis,
      100000 + prime * 10 + rank,
      seconds,
    )
    for prime, radices in prime_radices.items()
    for rank, basis in enumerate(radices)
  ]

  square_specs = (
    (29, (1, 1, 1, 4, 7, 14), (10, 12, 13, 24, 28), 1),
    (29, (1, 1, 1, 4, 7, 14), (10, 12, 13, 24, 28), 2),
    (37, (1, 1, 2, 5, 9, 18), (1, 9, 24, 24, 24, 29), 1),
    (37, (1, 2, 2, 4, 10, 17), (2, 2, 7, 7, 25, 31), 1),
    (37, (1, 2, 2, 4, 9, 18), (1, 11, 16, 17, 30, 36), 1),
    (37, (1, 2, 2, 4, 9, 18), (2, 2, 7, 7, 25, 31), 1),
    (37, (1, 2, 2, 5, 9, 17), (1, 9, 24, 24, 24, 29), 1),
    (37, (1, 2, 4, 4, 8, 17), (2, 2, 7, 7, 25, 31), 1),
  )
  for index, (modulus, input_basis, output_basis, auxiliary) in enumerate(
      square_specs
  ):
    result.append(square_job(
      f"square-n{modulus}-new-r{index}",
      modulus,
      input_basis,
      output_basis,
      auxiliary,
      110000 + index,
      seconds,
    ))
  return result


def run(job: Job, seconds: int) -> dict[str, object]:
  environment = os.environ.copy()
  environment.update({
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
  })
  log = RESULTS / f"{job.name}.log"
  with log.open("ab") as stream:
    process = subprocess.run(
      job.command,
      cwd=ROOT,
      env=environment,
      stdout=stream,
      stderr=subprocess.STDOUT,
      timeout=seconds + 900,
      check=False,
    )
  payload = {}
  if job.checkpoint.exists():
    payload = json.loads(job.checkpoint.read_text(encoding="utf-8"))
  return {
    "job": job.name,
    "status": payload.get("status", "failed"),
    "iterations": int(payload.get("iterations", 0)),
    "clauses": len(payload.get("clauses", ())),
    "coefficients": len(payload.get("coefficients", ())),
    "returncode": process.returncode,
  }


def promote(job: Job, result: dict[str, object]) -> None:
  if result["status"] != "sat" or not result["coefficients"]:
    return
  shutil.copy2(job.checkpoint, RESEARCH / f"breadth-{job.checkpoint.name}")
  subprocess.run(
    (str(PYTHON), "scripts/generate_qubo_mod_cache.py"),
    cwd=ROOT,
    check=True,
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--hours", type=float, default=3.0)
  parser.add_argument("--workers", type=int, default=16)
  args = parser.parse_args()
  if not 1 <= args.workers <= 16:
    parser.error("workers must be between 1 and 16")
  if not 0 < args.hours <= 12:
    parser.error("hours must be in (0, 12]")
  seconds = max(60, round(args.hours * 3600))
  selected = jobs(seconds)
  RESULTS.mkdir(parents=True, exist_ok=True)
  completed = []
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = {
      pool.submit(run, job, seconds): job for job in selected
    }
    for future in as_completed(futures):
      job = futures[future]
      try:
        result = future.result()
      except subprocess.TimeoutExpired:
        result = {
          "job": job.name,
          "status": "external-timeout",
          "iterations": 0,
          "clauses": 0,
          "coefficients": 0,
          "returncode": None,
        }
      completed.append(result)
      print(json.dumps(result), flush=True)
      promote(job, result)
      temporary = RESULTS / "summary.json.tmp"
      temporary.write_text(
        json.dumps({"jobs": len(selected), "results": completed}, indent=2)
        + "\n",
        encoding="utf-8",
      )
      temporary.replace(RESULTS / "summary.json")


if __name__ == "__main__":
  main()
