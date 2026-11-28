#!/usr/bin/env python3
"""Exhaust a same-size radix family with root-node normalized MILP bounds."""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import gap_free_subset_sum_bases
from scripts.scan_modular_square_bases import parse_basis


def save(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def compact(values) -> str:
  return "-".join(map(str, values))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--first-maximum", type=int, required=True)
  parser.add_argument("--second-maximum", type=int, required=True)
  parser.add_argument("--first-width", type=int, required=True)
  parser.add_argument("--first-total-min", type=int, required=True)
  parser.add_argument("--first-total-max", type=int, required=True)
  parser.add_argument("--second-basis", type=parse_basis, required=True)
  parser.add_argument("--output-width", type=int, required=True)
  parser.add_argument("--output-total-min", type=int, required=True)
  parser.add_argument("--output-total-max", type=int, required=True)
  parser.add_argument("--workers", type=int, default=32)
  parser.add_argument("--threads-per-worker", type=int, default=2)
  parser.add_argument("--timeout", type=float, default=90)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=3)
  parser.add_argument("--seed", type=int, default=34001)
  parser.add_argument("--results", type=Path, required=True)
  args = parser.parse_args()
  first_bases = tuple(
    basis
    for total in range(args.first_total_min, args.first_total_max + 1)
    for basis in gap_free_subset_sum_bases(total, args.first_width)
  )
  output_bases = tuple(
    basis
    for total in range(args.output_total_min, args.output_total_max + 1)
    for basis in gap_free_subset_sum_bases(total, args.output_width)
  )
  configurations = tuple(
    (first, tuple(args.second_basis), output)
    for first in first_bases for output in output_bases
  )
  args.results.mkdir(parents=True, exist_ok=True)
  python = ROOT / ".venv" / "bin" / "python"
  if not python.exists():
    python = Path(sys.executable)
  environment = os.environ.copy()
  environment.update({
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
  })

  def run(index, configuration):
    first, second, output = configuration
    name = (
      f"c{index:04d}-l{compact(first)}-r{compact(second)}"
      f"-o{compact(output)}"
    )
    checkpoint = args.results / f"{name}.json"
    log = args.results / f"{name}.log"
    if checkpoint.exists():
      payload = json.loads(checkpoint.read_text(encoding="utf-8"))
      return name, 0, payload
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
      "--node-limit", "1",
      "--heuristics", "0.05",
      "--seed", str(args.seed + index),
      "--checkpoint", str(checkpoint),
    ]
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
  statuses = Counter()
  manifest = args.results / "manifest.json"
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = {
      pool.submit(run, index, configuration): index
      for index, configuration in enumerate(configurations)
    }
    for future in as_completed(futures):
      name, returncode, payload = future.result()
      record = {
        "name": name,
        "returncode": returncode,
        "status": payload.get("status"),
        "normalized_margin": payload.get("normalized_margin"),
        "best_bound": payload.get("best_bound"),
        "runtime": payload.get("runtime"),
        "nodes": payload.get("nodes"),
      }
      records.append(record)
      statuses[str(record["status"])] += 1
      print(json.dumps(record), flush=True)
      save(manifest, {
        "relation": "direct-joint-multiplication-root-filter",
        "configurations": len(configurations),
        "completed": len(records),
        "statuses": dict(statuses),
        "survivors": [
          item for item in records
          if item["status"] in {"root_survivor", "sat", "timeout"}
        ],
      })


if __name__ == "__main__":
  main()
