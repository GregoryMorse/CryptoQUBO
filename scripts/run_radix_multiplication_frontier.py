#!/usr/bin/env python3
"""Rank and run compact redundant-radix multiplication CEGAR probes."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import itertools
import json
import math
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import gap_free_subset_sum_bases
from sat_qubo.multiplication_qubo import ExistentialRadixMultiplicationProblem


def compact(basis: tuple[int, ...]) -> str:
  return "-".join(map(str, basis))


def flexibility_score(problem: ExistentialRadixMultiplicationProblem):
  counts = tuple(len(rows) for rows in problem.semantic_groups().values())
  return (
    sum(count > 1 for count in counts),
    sum(math.log2(count) for count in counts),
    sum(counts),
    min(counts),
  )


def ranked(
    configs: set[tuple[tuple[int, ...], tuple[int, ...], tuple[int, ...]]]
):
  return sorted(
    configs,
    key=lambda item: (
      tuple(-value for value in flexibility_score(
        ExistentialRadixMultiplicationProblem(7, 7, *item)
      )),
      item,
    ),
  )


def save(path: Path, payload: dict) -> None:
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--workers", type=int, default=6)
  parser.add_argument("--threads-per-worker", type=int, default=2)
  parser.add_argument("--timeout", type=int, default=120)
  parser.add_argument("--iterations", type=int, default=100000)
  parser.add_argument("--seed", type=int, default=18001)
  parser.add_argument("--output-limit", type=int, default=24)
  parser.add_argument("--mixed-limit", type=int, default=12)
  parser.add_argument("--results", type=Path, required=True)
  args = parser.parse_args()
  args.results.mkdir(parents=True, exist_ok=True)

  binary_input = (1, 2, 4)
  binary_output = (1, 2, 4, 8, 16, 32)
  expanded_inputs = tuple(gap_free_subset_sum_bases(7, 4))
  expanded_outputs = tuple(gap_free_subset_sum_bases(49, 7))

  baseline = {(binary_input, binary_input, binary_output)}
  output_only = {
    (binary_input, binary_input, output) for output in expanded_outputs
  }
  one_input = {
    (basis, binary_input, binary_output) for basis in expanded_inputs
  }
  both_inputs = {
    tuple(sorted((left, right))) + (binary_output,)
    for left in expanded_inputs for right in expanded_inputs
  }
  mixed = {
    (basis, binary_input, output)
    for basis in expanded_inputs for output in expanded_outputs
  }
  selected = []
  selected.extend((config, 0, "baseline") for config in ranked(baseline))
  selected.extend(
    (config, 0, "output7")
    for config in ranked(output_only)[:args.output_limit]
  )
  selected.extend((config, 0, "input4") for config in ranked(one_input))
  selected.extend((config, 0, "inputs4") for config in ranked(both_inputs))
  selected.extend(
    (config, 0, "mixed")
    for config in ranked(mixed)[:args.mixed_limit]
  )
  selected.extend(
    (config, 1, "output7-a1")
    for config in ranked(output_only)[:max(4, args.output_limit // 2)]
  )
  selected.extend((config, 1, "input4-a1") for config in ranked(one_input))

  jobs = []
  for index, (config, auxiliary, family) in enumerate(selected):
    first, second, output = config
    name = (
      f"{family}-l{compact(first)}-r{compact(second)}"
      f"-o{compact(output)}-a{auxiliary}"
    )
    checkpoint = args.results / f"{name}.json"
    log = args.results / f"{name}.log"
    command = [
      str(ROOT / ".venv" / "bin" / "python"),
      "scripts/search_radix_multiplication_codebook_cegar.py",
      "--first-maximum", "7",
      "--second-maximum", "7",
      "--first-basis", ",".join(map(str, first)),
      "--second-basis", ",".join(map(str, second)),
      "--output-basis", ",".join(map(str, output)),
      "--auxiliary-bits", str(auxiliary),
      "--iterations", str(args.iterations),
      "--timeout", str(args.timeout),
      "--seed", str(args.seed + index),
      "--theory-backend", "gurobi",
      "--threads", str(args.threads_per_worker),
      "--soft-memory-limit-gb", "4",
      "--checkpoint", str(checkpoint),
      "--checkpoint-every", "25",
    ]
    jobs.append((name, command, checkpoint, log, family))

  environment = os.environ.copy()
  environment.update({
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
  })

  def run(job):
    name, command, checkpoint, log, family = job
    if checkpoint.exists():
      payload = json.loads(checkpoint.read_text(encoding="utf-8"))
      if payload.get("status") in {"sat", "unsat"}:
        return name, family, 0, payload
    with log.open("ab") as stream:
      result = subprocess.run(
        command,
        cwd=ROOT,
        env=environment,
        stdout=stream,
        stderr=subprocess.STDOUT,
        check=False,
      )
    payload = (
      json.loads(checkpoint.read_text(encoding="utf-8"))
      if checkpoint.exists() else {"status": "process_failure"}
    )
    return name, family, result.returncode, payload

  records = []
  manifest = args.results / "manifest.json"
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = {pool.submit(run, job): job[0] for job in jobs}
    for future in as_completed(futures):
      name, family, returncode, payload = future.result()
      record = {
        "name": name,
        "family": family,
        "returncode": returncode,
        "status": payload.get("status"),
        "visible_variables": payload.get("visible_variables"),
        "total_variables": payload.get("total_variables"),
        "iterations": payload.get("iterations"),
      }
      records.append(record)
      print(json.dumps(record), flush=True)
      save(manifest, {
        "relation": "radix-3x3-multiplication-frontier",
        "jobs": len(jobs),
        "completed": sorted(records, key=lambda item: item["name"]),
      })


if __name__ == "__main__":
  main()
