#!/usr/bin/env python3
"""Restart only multistart lanes after installing seed-dependent SAT phases."""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.run_remote_focused_discovery_round import (
  RESULTS,
  fixed_job,
  jobs,
)


NAMES = {
  "square-n29-a1-r1",
  "square-n29-a1-r2",
  "square-n29-a1-r3",
  "square-n29-a1-e6-c62-r1",
  "square-n29-a1-e6-c62-r2",
  "square-n29-a2-r1",
  "square-n37-a1-r1",
  "square-n37-a1-r2",
  "n81-k9-a2-r1",
}


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument(
    "--group",
    choices=("duplicates", "primes", "fixed"),
    default="duplicates",
  )
  args = parser.parse_args()
  all_jobs = jobs(21600)
  if args.group == "primes":
    selected = [job for job in all_jobs if job.name.startswith("p")]
  elif args.group == "fixed":
    selected = [
      job for job in all_jobs
      if job.name in {
        "n128-k2-a2-r1",
        "n128-k4-a3-r1",
        "n128-k8-a3-r1",
        "n128-k16-a4-r1",
      }
    ]
  else:
    selected = [job for job in all_jobs if job.name in NAMES]
    binary = (1, 2, 4, 8, 16, 32, 64)
    selected.append(fixed_job(
      "n81-k3-binary-a1-r1",
      81, 3, binary, binary, 1, 70601, 21600,
    ))
  environment = os.environ.copy()
  environment.update({
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
  })
  for job in selected:
    log = RESULTS / f"{job.name}.log"
    stream = log.open("ab")
    process = subprocess.Popen(
      job.command,
      cwd=ROOT,
      env=environment,
      stdout=stream,
      stderr=subprocess.STDOUT,
      start_new_session=True,
    )
    stream.close()
    print(job.name, process.pid, flush=True)


if __name__ == "__main__":
  main()
