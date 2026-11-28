#!/usr/bin/env python3
"""Run focused normalized Gurobi models for the compact 81/128 frontier."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parents[1]
PYTHON = ROOT / ".venv" / "bin" / "python"


def name(
    modulus: int,
    target: int,
    left: tuple[int, ...],
    right: tuple[int, ...],
) -> str:
  radix = lambda row: "-".join(map(str, row))
  return f"normalized-n{modulus}-k{target}-l{radix(left)}-r{radix(right)}"


def jobs() -> list[tuple[str, list[str], Path]]:
  specifications = []
  bases_81 = (
    (1, 1, 1, 1, 2, 5, 10, 20, 40),
    (1, 1, 1, 1, 3, 6, 8, 20, 40),
    (1, 1, 1, 2, 4, 8, 16, 16, 32),
  )
  for target in (3, 9):
    for index, left in enumerate(bases_81):
      specifications.append((
        81, target, left, bases_81[(index + 1) % len(bases_81)]
      ))

  bases_128 = (
    (1, 1, 2, 4, 8, 16, 32, 64),
    (1, 2, 2, 4, 8, 16, 32, 63),
  )
  for target in (2, 4, 8, 16):
    specifications.append((128, target, *bases_128))

  result = []
  for modulus, target, left, right in specifications:
    job_name = name(modulus, target, left, right)
    output = ROOT / "checkpoints" / f"{job_name}.json"
    command = [
      str(PYTHON),
      "scripts/search_fixed_modular_qubo.py",
      str(modulus),
      "--target", str(target),
      "--left-basis", ",".join(map(str, left)),
      "--right-basis", ",".join(map(str, right)),
      "--normalized",
      "--timeout", "3600",
      "--threads", "4",
      "--soft-memory-limit-gb", "8",
      "--output", str(output),
    ]
    result.append((job_name, command, output))
  return result


def existing_status(path: Path) -> str | None:
  if not path.exists():
    return None
  try:
    return json.loads(path.read_text(encoding="utf-8")).get("status")
  except (OSError, ValueError):
    return None


def run(job: tuple[str, list[str], Path]) -> dict[str, object]:
  job_name, command, output = job
  status = existing_status(output)
  if status in {"sat", "unsat"}:
    return {"job": job_name, "status": status, "skipped": True}
  log_path = ROOT / "logs" / f"{job_name}.log"
  environment = os.environ.copy()
  environment.update({
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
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
        timeout=3900,
      )
    except subprocess.TimeoutExpired:
      return {
        "job": job_name,
        "status": "hard-timeout",
        "returncode": None,
      }
  return {
    "job": job_name,
    "status": existing_status(output) or "failed",
    "returncode": process.returncode,
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--workers", type=int, default=4)
  args = parser.parse_args()
  if not 1 <= args.workers <= 4:
    parser.error("workers must be between one and four")
  (ROOT / "logs").mkdir(parents=True, exist_ok=True)
  (ROOT / "checkpoints").mkdir(parents=True, exist_ok=True)
  results = []
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = {pool.submit(run, job): job[0] for job in jobs()}
    for future in as_completed(futures):
      result = future.result()
      results.append(result)
      print(json.dumps(result), flush=True)
  summary = {
    "jobs": len(results),
    "statuses": {
      status: sum(item["status"] == status for item in results)
      for status in sorted({str(item["status"]) for item in results})
    },
    "results": results,
  }
  path = ROOT / "normalized-frontier-summary.json"
  temporary = path.with_suffix(".json.tmp")
  temporary.write_text(
    json.dumps(summary, indent=2) + "\n", encoding="utf-8"
  )
  temporary.replace(path)


if __name__ == "__main__":
  main()
