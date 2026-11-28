#!/usr/bin/env python3
"""Test flexible local codebook repair across adjacent solved primes."""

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

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE
from scripts.benchmark_prime_codebook_transfer_ladder import ladder_pairs


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--minimum-target", type=int, default=31)
  parser.add_argument("--maximum-target", type=int, default=47)
  parser.add_argument("--workers", type=int, default=4)
  parser.add_argument("--threads-per-worker", type=int, default=2)
  parser.add_argument("--timeout", type=float, default=120)
  parser.add_argument("--candidate-top-k", type=int, default=8)
  parser.add_argument("--structural-clause-batch", type=int, default=32)
  parser.add_argument(
    "--balanced-flip-half-sizes", type=int, nargs="+", default=(3, 4)
  )
  parser.add_argument("--output-directory", type=Path, required=True)
  args = parser.parse_args()
  pairs = tuple(
    pair for pair in ladder_pairs(args.cache)
    if args.minimum_target <= pair["target"] <= args.maximum_target
  )
  args.output_directory.mkdir(parents=True, exist_ok=True)
  environment = os.environ.copy()
  environment.update({
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
  })

  def run(pair: dict[str, object]) -> dict[str, object]:
    target = int(pair["target"])
    sources = tuple(map(int, pair["source_ensemble"]))
    checkpoint = args.output_directory / f"p{target}.json"
    log = checkpoint.with_suffix(".log")
    command = [
      sys.executable, "scripts/search_modular_codebook_cegar.py",
      str(target), "--target", "1",
      "--left-basis", ",".join(map(str, pair["left_basis"])),
      "--right-basis", ",".join(map(str, pair["right_basis"])),
      "--source-moduli", ",".join(map(str, sources)),
      "--candidate-top-k", str(args.candidate_top_k),
      "--iterations", "100000", "--timeout", str(args.timeout),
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
      "source_moduli": sources,
      "target": target,
      "variables": pair["variables"],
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
  records = []
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = {pool.submit(run, pair): pair for pair in pairs}
    for future in as_completed(futures):
      record = future.result()
      records.append(record)
      ordered = sorted(records, key=lambda row: int(row["target"]))
      payload = {
        "format": "cryptoqubo.prime-codebook-repair-ladder.v1",
        "cache": args.cache.as_posix(),
        "candidate_top_k": args.candidate_top_k,
        "structural_clause_batch": args.structural_clause_batch,
        "balanced_flip_half_sizes": args.balanced_flip_half_sizes,
        "jobs": len(pairs),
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
