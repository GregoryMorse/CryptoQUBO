#!/usr/bin/env python3
"""Run the focused post-audit modular-QUBO discovery campaign.

The campaign deliberately avoids the zero-margin alternating LP and eager
local-clause precompilers.  It combines:

* separated persistent SAT/Gurobi complement search for primes 71--83;
* resumed exact CEGAR checkpoints for modular squaring; and
* small-auxiliary exact CEGAR at the missing 81/128 residue classes.

Every lane has a fixed wall clock, uses two Gurobi threads, and writes an
independent atomic checkpoint.  Successful, exhaustively verified checkpoints
are copied into the catalog input directory and the JSON/text cache is
regenerated as each lane completes.
"""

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
RESULTS = RESEARCH / "focused_round_20260726"
PILOT = RESEARCH / "exact_cegar_pilot"


@dataclass(frozen=True)
class Job:
  name: str
  command: tuple[str, ...]
  checkpoint: Path
  seed_checkpoint: Path | None = None


def complement_job(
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
    "--target", "1",
    "--left-basis", ",".join(map(str, basis)),
    "--right-basis", ",".join(map(str, basis)),
    "--iterations", "1000000",
    "--timeout", str(seconds),
    "--seed", str(seed),
    "--master", "sat",
    "--theory-backend", "gurobi",
    "--threads", "2",
    "--soft-memory-limit-gb", "8",
    "--theory-initial-rows", "1024",
    "--theory-separation-batch", "256",
    "--shrink-farkas-every", "25",
    "--exact-certificate-every", "25",
    "--progress-every", "25",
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
    *,
    seed_checkpoint: str,
    output_exceptions: int | None = None,
    input_carry_cost: int | None = None,
) -> Job:
  checkpoint = RESULTS / f"{name}.json"
  command = [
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
    "--shrink-farkas-every", "20",
    "--checkpoint", str(checkpoint),
    "--checkpoint-every", "100",
  ]
  if output_exceptions is not None:
    command.extend(("--max-output-exceptions", str(output_exceptions)))
  if input_carry_cost is not None:
    command.extend(("--max-input-carry-cost", str(input_carry_cost)))
  return Job(
    name, tuple(command), checkpoint, PILOT / seed_checkpoint
  )


def fixed_job(
    name: str,
    modulus: int,
    target: int,
    left_basis: tuple[int, ...],
    right_basis: tuple[int, ...],
    auxiliary_bits: int,
    seed: int,
    seconds: int,
    *,
    seed_checkpoint: str | None = None,
) -> Job:
  checkpoint = RESULTS / f"{name}.json"
  return Job(name, (
    str(PYTHON),
    "scripts/search_modular_codebook_cegar.py",
    str(modulus),
    "--target", str(target),
    "--left-basis", ",".join(map(str, left_basis)),
    "--right-basis", ",".join(map(str, right_basis)),
    "--auxiliary-bits", str(auxiliary_bits),
    "--iterations", "1000000",
    "--timeout", str(seconds),
    "--seed", str(seed),
    "--master", "sat",
    "--theory-backend", "gurobi",
    "--threads", "2",
    "--soft-memory-limit-gb", "8",
    "--shrink-farkas-every", "20",
    "--checkpoint", str(checkpoint),
    "--checkpoint-every", "100",
  ), checkpoint, PILOT / seed_checkpoint if seed_checkpoint else None)


def jobs(seconds: int) -> list[Job]:
  prime_radices = {
    71: (
      (1, 1, 1, 1, 3, 6, 11, 21, 26),
      (1, 1, 1, 1, 3, 6, 12, 20, 26),
    ),
    73: (
      (1, 1, 1, 1, 3, 4, 10, 20, 32),
      (1, 1, 1, 1, 3, 4, 10, 19, 33),
    ),
    79: (
      (1, 1, 1, 1, 3, 6, 10, 21, 35),
      (1, 1, 1, 1, 4, 7, 11, 16, 37),
    ),
    83: (
      (1, 1, 1, 1, 3, 6, 12, 22, 36),
      (1, 1, 1, 1, 3, 5, 11, 22, 38),
    ),
  }
  result = [
    complement_job(
      f"p{prime}-w9-r{rank}-s{50000 + prime + rank}",
      prime,
      basis,
      50000 + prime + rank,
      seconds,
    )
    for prime, radices in prime_radices.items()
    for rank, basis in enumerate(radices)
  ]

  n29_input = (1, 1, 1, 4, 7, 14)
  n29_output = (5, 7, 13, 15, 18)
  n37_input = (1, 2, 4, 4, 10, 15)
  n37_output = (2, 2, 7, 7, 25, 31)
  for index in range(4):
    result.append(square_job(
      f"square-n29-a1-r{index}", 29, n29_input, n29_output, 1,
      61000 + index, seconds,
      seed_checkpoint="square-n29-a1-alt.json",
    ))
  for index in range(3):
    result.append(square_job(
      f"square-n29-a1-e6-c62-r{index}",
      29, n29_input, n29_output, 1, 62000 + index, seconds,
      seed_checkpoint="square-n29-a1-e6-c62.json",
      output_exceptions=6,
      input_carry_cost=62,
    ))
  for index in range(2):
    result.append(square_job(
      f"square-n29-a2-r{index}", 29, n29_input, n29_output, 2,
      63000 + index, seconds,
      seed_checkpoint="square-n29-a2-alt.json",
    ))
  for index in range(3):
    result.append(square_job(
      f"square-n37-a1-r{index}", 37, n37_input, n37_output, 1,
      64000 + index, seconds,
      seed_checkpoint="square-n37-a1-top.json",
    ))

  binary = (1, 2, 4, 8, 16, 32, 64)
  fixed_specs = (
    ("n128-k2-a2", 128, 2, binary, binary, 2, None, 2),
    ("n128-k4-a3", 128, 4, binary, binary, 3, None, 2),
    ("n128-k8-a3", 128, 8, binary, binary, 3, None, 2),
    ("n128-k16-a4", 128, 16, binary, binary, 4, None, 2),
    (
      "n81-k3-a1", 81, 3,
      (1, 1, 1, 1, 2, 5, 10, 20, 40),
      (1, 1, 1, 1, 3, 6, 8, 20, 40),
      1, None, 2,
    ),
    (
      "n81-k9-a2", 81, 9, binary, binary, 2,
      "n81-k9-a2-binary.json", 2,
    ),
  )
  seed = 70000
  for (
      prefix, modulus, target, left, right, auxiliary,
      seed_checkpoint, count
  ) in fixed_specs:
    for index in range(count):
      result.append(fixed_job(
        f"{prefix}-r{index}",
        modulus, target, left, right, auxiliary,
        seed + index, seconds,
        seed_checkpoint=seed_checkpoint,
      ))
    seed += 100
  return result


def run(job: Job, external_grace: int) -> dict[str, object]:
  if (
      not job.checkpoint.exists()
      and job.seed_checkpoint is not None
      and job.seed_checkpoint.exists()
  ):
    shutil.copy2(job.seed_checkpoint, job.checkpoint)
  log = RESULTS / f"{job.name}.log"
  environment = os.environ.copy()
  environment.update({
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
  })
  with log.open("ab") as stream:
    process = subprocess.run(
      job.command,
      cwd=ROOT,
      env=environment,
      stdout=stream,
      stderr=subprocess.STDOUT,
      timeout=external_grace,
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
  destination = RESEARCH / f"focused-{job.checkpoint.name}"
  shutil.copy2(job.checkpoint, destination)
  subprocess.run(
    (str(PYTHON), "scripts/generate_qubo_mod_cache.py"),
    cwd=ROOT,
    check=True,
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--workers", type=int, default=32)
  parser.add_argument("--hours", type=float, default=6.0)
  args = parser.parse_args()
  if not 1 <= args.workers <= 40:
    parser.error("workers must be between 1 and 40")
  if not 0 < args.hours <= 24:
    parser.error("hours must be in (0, 24]")
  seconds = max(60, round(args.hours * 3600))
  selected_jobs = jobs(seconds)
  RESULTS.mkdir(parents=True, exist_ok=True)
  completed = []
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = {
      pool.submit(run, job, seconds + 900): job for job in selected_jobs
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
        json.dumps({"jobs": len(selected_jobs), "results": completed}, indent=2)
        + "\n",
        encoding="utf-8",
      )
      temporary.replace(RESULTS / "summary.json")


if __name__ == "__main__":
  main()
