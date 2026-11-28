#!/usr/bin/env python3
"""Reconstruct solved prime leaves using only transferable trade schemas."""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
from pathlib import Path
import subprocess
import sys

from sympy import isprime

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache


def solved_prime_leaves(
    cache_path: Path, minimum_prime: int, maximum_prime: int
) -> tuple[dict[str, object], ...]:
  records = []
  for (modulus, target, square), entry in sorted(
      load_modular_cache(cache_path).items()
  ):
    if not (
        minimum_prime <= modulus <= maximum_prime
        and target == 1 and not square and isprime(modulus)
        and not entry[7]
    ):
      continue
    records.append({
      "modulus": modulus,
      "left_basis": tuple(map(int, entry[2])),
      "right_basis": tuple(map(int, entry[3])),
      "variables": int(entry[0]) + int(entry[1]),
    })
  return tuple(records)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--minimum-prime", type=int, default=29)
  parser.add_argument("--maximum-prime", type=int, default=47)
  parser.add_argument("--workers", type=int, default=4)
  parser.add_argument("--threads-per-worker", type=int, default=2)
  parser.add_argument("--timeout", type=float, default=120)
  parser.add_argument("--iterations", type=int, default=100000)
  parser.add_argument(
    "--balanced-flip-half-sizes", type=int, nargs="+", default=(3, 4, 5)
  )
  parser.add_argument("--structural-clause-batch", type=int, default=1)
  parser.add_argument("--output-directory", type=Path, required=True)
  args = parser.parse_args()
  if args.workers < 1 or args.threads_per_worker < 1:
    parser.error("worker and thread counts must be positive")
  leaves = solved_prime_leaves(
    args.cache, args.minimum_prime, args.maximum_prime
  )
  args.output_directory.mkdir(parents=True, exist_ok=True)
  environment = os.environ.copy()
  environment.update({
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
  })

  def run(leaf: dict[str, object]) -> dict[str, object]:
    modulus = int(leaf["modulus"])
    checkpoint = args.output_directory / f"p{modulus}.json"
    log = checkpoint.with_suffix(".log")
    command = [
      sys.executable, "scripts/search_modular_codebook_cegar.py",
      str(modulus), "--target", "1",
      "--left-basis", ",".join(map(str, leaf["left_basis"])),
      "--right-basis", ",".join(map(str, leaf["right_basis"])),
      "--iterations", str(args.iterations),
      "--timeout", str(args.timeout),
      "--master", "sat", "--theory-backend", "gurobi",
      "--threads", str(args.threads_per_worker),
      "--soft-memory-limit-gb", "4",
      "--shrink-farkas-every", "1",
      "--balanced-flip-half-sizes",
      *map(str, args.balanced_flip_half_sizes),
      "--structural-clause-batch", str(args.structural_clause_batch),
      "--checkpoint", str(checkpoint), "--checkpoint-every", "1",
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
      **leaf,
      "status": payload.get("status"),
      "iterations": payload.get("iterations"),
      "clauses": len(payload.get("clauses", ())),
      "clause_kind_counts": payload.get("clause_kind_counts", {}),
      "structural_clauses": payload.get("structural_clauses"),
      "farkas_clauses": payload.get("farkas_clauses"),
      "structural_fraction_of_learned": payload.get(
        "structural_fraction_of_learned"
      ),
      "returncode": completed.returncode,
      "checkpoint": checkpoint.as_posix(),
    }

  manifest = args.output_directory / "manifest.json"
  records: list[dict[str, object]] = []
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = {pool.submit(run, leaf): leaf for leaf in leaves}
    for future in as_completed(futures):
      record = future.result()
      records.append(record)
      ordered = sorted(records, key=lambda row: int(row["modulus"]))
      payload = {
        "format": "cryptoqubo.prime-structural-cegar-ladder.v1",
        "cache": args.cache.as_posix(),
        "minimum_prime": args.minimum_prime,
        "maximum_prime": args.maximum_prime,
        "balanced_flip_half_sizes": args.balanced_flip_half_sizes,
        "structural_clause_batch": args.structural_clause_batch,
        "jobs": len(leaves),
        "completed": ordered,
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
