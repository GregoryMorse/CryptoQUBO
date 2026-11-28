#!/usr/bin/env python3
"""Run the high-yield compact modular discovery wave on a large server.

The jobs are intentionally ordered: previously positive-margin n=81
instances come first, followed by the incomplete modulo-128 classes, compact
modular squares, and fresh-seed unit-prime searches.  Every job has an atomic
JSON result or resumable checkpoint and a separate log.
"""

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

from scripts.rank_complement_radices import (
  rank_symmetric_complement_radices,
)


PYTHON = ROOT / ".venv" / "bin" / "python"
RESULTS = ROOT / "research_results" / "fixed_modular_qubo" / "discovery_wave"


def radix(basis: tuple[int, ...]) -> str:
  return ",".join(map(str, basis))


def normalized_product(
    name: str,
    modulus: int,
    target: int,
    left: tuple[int, ...],
    right: tuple[int, ...],
    auxiliary_bits: int,
    seed: int,
    *structure: str,
) -> tuple[str, list[str], Path]:
  output = RESULTS / f"{name}.json"
  command = [
    str(PYTHON),
    "scripts/search_fixed_modular_qubo.py",
    str(modulus),
    "--target", str(target),
    "--left-basis", radix(left),
    "--right-basis", radix(right),
    "--auxiliary-bits", str(auxiliary_bits),
    "--normalized",
    "--timeout", "10800",
    "--recovery-timeout", "900",
    "--seed", str(seed),
    "--threads", "4",
    "--soft-memory-limit-gb", "8",
    "--output", str(output),
    *structure,
  ]
  return name, command, output


def normalized_square(
    name: str,
    modulus: int,
    input_basis: tuple[int, ...],
    output_basis: tuple[int, ...],
    auxiliary_bits: int,
    seed: int,
) -> tuple[str, list[str], Path]:
  output = RESULTS / f"{name}.json"
  command = [
    str(PYTHON),
    "scripts/scan_modular_square_bases.py",
    str(modulus),
    "--input-basis", radix(input_basis),
    "--output-basis", radix(output_basis),
    "--rank-limit", "1",
    "--max-pairs", "1",
    "--fixed-codebook-trials", "0",
    "--alternating-seconds", "0",
    "--grouped-integer-seconds", "0",
    "--minimum-auxiliary-bits", str(auxiliary_bits),
    "--maximum-auxiliary-bits", str(auxiliary_bits),
    "--timeout-per-instance", "10800",
    "--recovery-timeout", "900",
    "--seed", str(seed),
    "--threads", "4",
    "--soft-memory-limit-gb", "8",
    "--stop-after-feasible",
    "--output", str(output),
  ]
  return name, command, output


def complement_prime(
    modulus: int,
    left: tuple[int, ...],
    right: tuple[int, ...],
    seed: int,
) -> tuple[str, list[str], Path]:
  name = f"prime-n{modulus}-s{seed}"
  output = RESULTS / f"{name}.json"
  command = [
    str(PYTHON),
    "scripts/search_complement_modular_qubo.py",
    str(modulus),
    "--target", "1",
    "--left-basis", radix(left),
    "--right-basis", radix(right),
    "--alternating-lp",
    "--lp-backend", "gurobi",
    "--threads", "4",
    "--soft-memory-limit-gb", "8",
    "--restarts", "240",
    "--steps", "120",
    "--separation-batch", "512",
    "--timeout", "10800",
    "--seed", str(seed),
    "--checkpoint", str(output),
  ]
  return name, command, output


def jobs() -> list[tuple[str, list[str], Path]]:
  binary_7 = (1, 2, 4, 8, 16, 32, 64)
  radix_81_a = (1, 1, 1, 1, 3, 6, 8, 20, 40)
  radix_81_b = (1, 1, 1, 2, 4, 8, 16, 16, 32)
  result = [
    # These two exact radix pairs previously reached positive normalized
    # margin but lost their selected zero-auxiliary codebooks in recovery.
    normalized_product(
      "n81-k3-zero-a-b-s41", 81, 3, radix_81_a, radix_81_b, 0, 41
    ),
    normalized_product(
      "n81-k3-zero-b-a-s43", 81, 3, radix_81_b, radix_81_a, 0, 43
    ),
    # Valuation sum two has three cases; two auxiliary color bits are the
    # first compact target, with one wider retry behind it.
    normalized_product(
      "n81-k9-a2-valuation-s47",
      81, 9, binary_7, binary_7, 2, 47,
      "--auxiliary-color-by-left-valuation",
    ),
    normalized_product(
      "n81-k9-a3-valuation-unit9-s53",
      81, 9, binary_7, binary_7, 3, 53,
      "--auxiliary-color-by-left-valuation",
      "--auxiliary-color-left-unit-depth", "2",
    ),
    normalized_product(
      "n128-k2-a1-s59", 128, 2, binary_7, binary_7, 1, 59
    ),
    normalized_square(
      "square-n29-a1-s61",
      29,
      (1, 1, 1, 4, 7, 14),
      (10, 12, 13, 24, 28),
      1,
      61,
    ),
    normalized_product(
      "n128-k16-a3-unit8-s67",
      128, 16, binary_7, binary_7, 3, 67,
      "--auxiliary-color-by-left-valuation",
      "--auxiliary-color-left-unit-depth", "3",
    ),
    normalized_product(
      "n128-k16-a4-unit8-s71",
      128, 16, binary_7, binary_7, 4, 71,
      "--auxiliary-color-by-left-valuation",
      "--auxiliary-color-left-unit-depth", "3",
    ),
    normalized_square(
      "square-n29-a2-s73",
      29,
      (1, 1, 1, 4, 7, 14),
      (10, 12, 13, 24, 28),
      2,
      73,
    ),
  ]

  # Fresh random walks on the best degree-two complement radices, not repeats
  # of the terminal 2025 campaign seeds.
  for modulus, seed in zip((71, 73, 79, 83), (50071, 50073, 50079, 50083)):
    ranked = rank_symmetric_complement_radices(
      modulus, 8, 8, target=1
    )
    bases = [basis for _score, basis in ranked]
    result.append(complement_prime(modulus, bases[0], bases[1], seed))
    result.append(complement_prime(
      modulus, bases[0], bases[0], seed + 1000
    ))
  return result


def existing_status(path: Path) -> str | None:
  if not path.exists():
    return None
  try:
    return json.loads(path.read_text(encoding="utf-8")).get("status")
  except (OSError, ValueError):
    return None


def run(job: tuple[str, list[str], Path]) -> dict[str, object]:
  name, command, output = job
  status = existing_status(output)
  if status in {"sat", "unsat"}:
    return {"job": name, "status": status, "skipped": True}
  log_path = RESULTS / f"{name}.log"
  environment = os.environ.copy()
  environment.update({
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "HIGHS_THREADS": "1",
  })
  with log_path.open("wb") as log:
    try:
      process = subprocess.run(
        command,
        cwd=ROOT,
        env=environment,
        stdout=log,
        stderr=subprocess.STDOUT,
        check=False,
        timeout=12600,
      )
    except subprocess.TimeoutExpired:
      return {"job": name, "status": "hard_timeout", "returncode": None}
  return {
    "job": name,
    "status": existing_status(output) or "failed",
    "returncode": process.returncode,
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--workers", type=int, default=6)
  args = parser.parse_args()
  if not 1 <= args.workers <= 8:
    parser.error("workers must be between one and eight")
  RESULTS.mkdir(parents=True, exist_ok=True)
  all_jobs = jobs()
  completed = []
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = {pool.submit(run, job): job[0] for job in all_jobs}
    for future in as_completed(futures):
      record = future.result()
      completed.append(record)
      print(json.dumps(record), flush=True)
  summary = {
    "jobs": len(completed),
    "results": completed,
  }
  temporary = RESULTS / "summary.json.tmp"
  temporary.write_text(
    json.dumps(summary, indent=2) + "\n", encoding="utf-8"
  )
  temporary.replace(RESULTS / "summary.json")


if __name__ == "__main__":
  main()
