#!/usr/bin/env python3
"""Run a short exact SAT/Gurobi CEGAR calibration on the hard frontier."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parents[1]
PYTHON = ROOT / ".venv" / "bin" / "python"
RESULTS = (
  ROOT / "research_results" / "fixed_modular_qubo" / "exact_cegar_pilot"
)


def fixed_job(
    name: str,
    modulus: int,
    target: int,
    left: tuple[int, ...],
    right: tuple[int, ...],
    auxiliary_bits: int,
    seed: int,
    *,
    shrink: bool = False,
) -> tuple[str, list[str], Path]:
  checkpoint = RESULTS / f"{name}.json"
  command = [
    str(PYTHON),
    "scripts/search_modular_codebook_cegar.py",
    str(modulus),
    "--target", str(target),
    "--left-basis", ",".join(map(str, left)),
    "--right-basis", ",".join(map(str, right)),
    "--auxiliary-bits", str(auxiliary_bits),
    "--iterations", "50000",
    "--timeout", "900",
    "--seed", str(seed),
    "--master", "sat",
    "--theory-backend", "gurobi",
    "--threads", "2",
    "--soft-memory-limit-gb", "8",
    "--checkpoint", str(checkpoint),
    "--checkpoint-every", "100",
  ]
  if not shrink:
    command.append("--no-shrink-farkas")
  return name, command, checkpoint


def square_job(
    name: str,
    modulus: int,
    input_basis: tuple[int, ...],
    output_basis: tuple[int, ...],
    auxiliary_bits: int,
    seed: int,
) -> tuple[str, list[str], Path]:
  checkpoint = RESULTS / f"{name}.json"
  command = [
    str(PYTHON),
    "scripts/search_modular_square_codebook_cegar.py",
    str(modulus),
    "--input-basis", ",".join(map(str, input_basis)),
    "--output-basis", ",".join(map(str, output_basis)),
    "--auxiliary-bits", str(auxiliary_bits),
    "--iterations", "50000",
    "--timeout", "900",
    "--seed", str(seed),
    "--theory-backend", "gurobi",
    "--threads", "2",
    "--soft-memory-limit-gb", "8",
    "--no-shrink-farkas",
    "--checkpoint", str(checkpoint),
    "--checkpoint-every", "100",
  ]
  return name, command, checkpoint


def jobs() -> list[tuple[str, list[str], Path]]:
  binary_7 = (1, 2, 4, 8, 16, 32, 64)
  radix_81_a = (1, 1, 1, 1, 2, 5, 10, 20, 40)
  radix_81_b = (1, 1, 1, 1, 3, 6, 8, 20, 40)
  p71_left = (1, 1, 1, 3, 5, 8, 18, 34)
  p71_right = (1, 1, 1, 3, 5, 10, 18, 32)
  return [
    fixed_job(
      "p71-a0-full-core", 71, 1, p71_left, p71_right, 0, 21071
    ),
    fixed_job(
      "p71-a0-shrunk-core",
      71, 1, p71_left, p71_right, 0, 22071, shrink=True,
    ),
    fixed_job(
      "n81-k3-a0-redundant",
      81, 3, radix_81_a, radix_81_b, 0, 23081,
    ),
    fixed_job(
      "n81-k9-a2-binary",
      81, 9, binary_7, binary_7, 2, 24081,
    ),
    fixed_job(
      "n128-k2-a1-binary",
      128, 2, binary_7, binary_7, 1, 25128,
    ),
    square_job(
      "square-n29-a1-alt",
      29, (1, 1, 1, 4, 7, 14), (5, 7, 13, 15, 18), 1, 26029,
    ),
    square_job(
      "square-n29-a2-alt",
      29, (1, 1, 1, 4, 7, 14), (5, 7, 13, 15, 18), 2, 27029,
    ),
    square_job(
      "square-n37-a1-top",
      37, (1, 2, 4, 4, 10, 15), (2, 2, 7, 7, 25, 31), 1, 28037,
    ),
  ]


def run(job: tuple[str, list[str], Path]) -> dict:
  name, command, checkpoint = job
  log = RESULTS / f"{name}.log"
  environment = os.environ.copy()
  environment.update({
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
  })
  with log.open("wb") as stream:
    process = subprocess.run(
      command,
      cwd=ROOT,
      env=environment,
      stdout=stream,
      stderr=subprocess.STDOUT,
      check=False,
      timeout=1050,
    )
  status = "failed"
  iterations = clauses = 0
  coefficients = 0
  if checkpoint.exists():
    payload = json.loads(checkpoint.read_text(encoding="utf-8"))
    status = payload.get("status", "unknown")
    iterations = int(payload.get("iterations", 0))
    clauses = len(payload.get("clauses", ()))
    coefficients = len(payload.get("coefficients", ()))
  return {
    "job": name,
    "status": status,
    "iterations": iterations,
    "clauses": clauses,
    "coefficients": coefficients,
    "returncode": process.returncode,
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--workers", type=int, default=8)
  args = parser.parse_args()
  if not 1 <= args.workers <= 8:
    parser.error("workers must be between one and eight")
  RESULTS.mkdir(parents=True, exist_ok=True)
  completed = []
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = [pool.submit(run, job) for job in jobs()]
    for future in as_completed(futures):
      result = future.result()
      completed.append(result)
      print(json.dumps(result), flush=True)
  summary = {"jobs": len(completed), "results": completed}
  temporary = RESULTS / "summary.json.tmp"
  temporary.write_text(
    json.dumps(summary, indent=2) + "\n", encoding="utf-8"
  )
  temporary.replace(RESULTS / "summary.json")


if __name__ == "__main__":
  main()
