#!/usr/bin/env python3
"""Reconstruct known prime leaves under their exact antipodal code symmetry."""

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

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--primes", default="37,41,43,47")
  parser.add_argument("--workers", type=int, default=4)
  parser.add_argument("--threads-per-worker", type=int, default=2)
  parser.add_argument("--timeout", type=float, default=120)
  parser.add_argument("--output-directory", type=Path, required=True)
  args = parser.parse_args()
  primes = tuple(int(value) for value in args.primes.split(",") if value)
  cache = load_modular_cache(args.cache)
  leaves = []
  for prime in primes:
    entry = cache[(prime, 1, False)]
    if entry[7] or sum(entry[2]) % prime or sum(entry[3]) % prime:
      parser.error(f"p={prime} is not a zero-auxiliary antipodal radix")
    leaves.append((prime, tuple(entry[2]), tuple(entry[3])))
  args.output_directory.mkdir(parents=True, exist_ok=True)
  environment = os.environ.copy()
  environment.update({
    "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
  })

  def run(leaf):
    prime, left_basis, right_basis = leaf
    checkpoint = args.output_directory / f"p{prime}.json"
    log = checkpoint.with_suffix(".log")
    command = [
      sys.executable, "scripts/search_complement_modular_qubo.py",
      str(prime), "--target", "1",
      "--left-basis", ",".join(map(str, left_basis)),
      "--right-basis", ",".join(map(str, right_basis)),
      "--iterations", "100000", "--timeout", str(args.timeout),
      "--seed", str(83000 + prime),
      "--checkpoint", str(checkpoint), "--checkpoint-every", "1",
      "--theory-backend", "gurobi", "--exact-certificate-every", "100000",
      "--threads", str(args.threads_per_worker),
      "--soft-memory-limit-gb", "4", "--progress-every", "10",
      "--balanced-flip-half-sizes", "3", "4", "5",
    ]
    with log.open("wb") as stream:
      completed = subprocess.run(
        command, cwd=ROOT, env=environment, stdout=stream,
        stderr=subprocess.STDOUT, check=False,
      )
    payload = (
      json.loads(checkpoint.read_text(encoding="utf-8"))
      if checkpoint.exists() else {"status": "process_failure"}
    )
    return {
      "modulus": prime,
      "left_basis": left_basis,
      "right_basis": right_basis,
      "status": payload.get("status"),
      "iterations": payload.get("iterations"),
      "trade_clauses": payload.get("trade_clauses"),
      "heuristic_clauses": payload.get("heuristic_clauses"),
      "trade_kind_counts": payload.get("trade_kind_counts", {}),
      "returncode": completed.returncode,
      "checkpoint": checkpoint.as_posix(),
    }

  manifest = args.output_directory / "manifest.json"
  records = []
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = {pool.submit(run, leaf): leaf for leaf in leaves}
    for future in as_completed(futures):
      record = future.result()
      records.append(record)
      payload = {
        "format": "cryptoqubo.prime-complement-reconstruction.v1",
        "jobs": len(leaves),
        "completed": sorted(records, key=lambda row: row["modulus"]),
        "status_counts": dict(sorted(Counter(
          row["status"] for row in records
        ).items())),
      }
      temporary = manifest.with_suffix(".json.tmp")
      temporary.write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8"
      )
      temporary.replace(manifest)
      print(json.dumps(record), flush=True)


if __name__ == "__main__":
  main()
