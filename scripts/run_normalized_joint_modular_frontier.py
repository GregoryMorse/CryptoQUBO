#!/usr/bin/env python3
"""Run direct normalized complement MILPs on the best campaign candidates."""

from __future__ import annotations

import argparse
from collections import defaultdict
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
  parser.add_argument("manifest", type=Path)
  parser.add_argument("--per-key", type=int, default=1)
  parser.add_argument("--workers", type=int, default=4)
  parser.add_argument("--threads-per-worker", type=int, default=16)
  parser.add_argument("--timeout", type=float, default=900)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=16)
  parser.add_argument("--results", type=Path, required=True)
  args = parser.parse_args()
  source = json.loads(args.manifest.read_text(encoding="utf-8"))
  by_key = defaultdict(list)
  for record in source.get("completed", ()):
    if record.get("best_score") is not None:
      by_key[(int(record["modulus"]), int(record["target"]))].append(record)
  selected = []
  for key, records in sorted(by_key.items()):
    records.sort(key=lambda record: tuple(record["best_score"]))
    selected.extend(records[:args.per_key])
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

  def run(index, record):
    left = tuple(map(int, record["left_basis"]))
    right = tuple(map(int, record["right_basis"]))
    modulus = int(record["modulus"])
    target = int(record["target"])
    name = (
      f"n{modulus}-k{target}-l{compact(left)}-r{compact(right)}"
    )
    checkpoint = args.results / f"{name}.json"
    log = args.results / f"{name}.log"
    command = [
      str(python), "scripts/search_complement_modular_qubo.py",
      str(modulus), "--target", str(target),
      "--left-basis", ",".join(map(str, left)),
      "--right-basis", ",".join(map(str, right)),
      "--normalized-joint-milp",
      "--lp-backend", "gurobi",
      "--selector-formulation", "indicator",
      "--threads", str(args.threads_per_worker),
      "--soft-memory-limit-gb", str(args.soft_memory_limit_gb),
      "--timeout", str(args.timeout),
      "--seed", str(36001 + index),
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
  manifest = args.results / "manifest.json"
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = {
      pool.submit(run, index, record): record
      for index, record in enumerate(selected)
    }
    for future in as_completed(futures):
      name, returncode, payload = future.result()
      record = {
        "name": name,
        "returncode": returncode,
        "status": payload.get("status"),
        "normalized_margin": payload.get("normalized_margin"),
      }
      records.append(record)
      print(json.dumps(record), flush=True)
      save(manifest, {
        "relation": "normalized-joint-modular-frontier",
        "jobs": len(selected),
        "completed": sorted(records, key=lambda item: item["name"]),
      })


if __name__ == "__main__":
  main()
