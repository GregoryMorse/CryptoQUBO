#!/usr/bin/env python3
"""Calibrate catalog-codebook transfer on solved adjacent prime leaves."""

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


def ladder_pairs(cache_path: Path, minimum_prime: int = 29):
  cache = load_modular_cache(cache_path)
  by_variables: dict[int, list[tuple[int, tuple]]] = {}
  for (modulus, target, square), entry in sorted(cache.items()):
    if (
        square or target != 1 or not isprime(modulus)
        or modulus < minimum_prime or entry[7]
    ):
      continue
    variables = int(entry[0]) + int(entry[1])
    by_variables.setdefault(variables, []).append((modulus, entry))
  pairs = []
  for variables, records in sorted(by_variables.items()):
    for index in range(1, len(records)):
      target, entry = records[index]
      prior = tuple(modulus for modulus, _entry in records[:index])
      pairs.append({
        "variables": variables,
        "source": prior[-1],
        "source_ensemble": prior[-3:],
        "target": target,
        "left_basis": tuple(map(int, entry[2])),
        "right_basis": tuple(map(int, entry[3])),
      })
  return tuple(pairs)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--minimum-prime", type=int, default=29)
  parser.add_argument("--workers", type=int, default=8)
  parser.add_argument("--timeout", type=float, default=90)
  parser.add_argument("--ranks", type=int, default=4)
  parser.add_argument("--top-k", type=int, default=4)
  parser.add_argument("--seeds", type=int, default=4)
  parser.add_argument("--output-directory", type=Path, required=True)
  args = parser.parse_args()
  if min(args.workers, args.ranks, args.top_k, args.seeds) < 1:
    parser.error("worker and variant counts must be positive")
  pairs = ladder_pairs(args.cache, args.minimum_prime)
  args.output_directory.mkdir(parents=True, exist_ok=True)
  environment = os.environ.copy()
  environment.update({
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
  })
  jobs = []
  for pair in pairs:
    source_sets = dict((sources, source_kind) for source_kind, sources in (
      ("previous", (pair["source"],)),
      ("ensemble", pair["source_ensemble"]),
    ))
    for sources, source_kind in source_sets.items():
      for rank in range(args.ranks):
        jobs.append((pair, source_kind, sources, rank, 1, 0))
      for seed in range(args.seeds):
        jobs.append((pair, source_kind, sources, 0, args.top_k, seed))

  def run(job):
    pair, source_kind, sources, rank, top_k, seed = job
    tag = (
      f"p{pair['source']}-to-p{pair['target']}-{source_kind}-"
      f"r{rank}-k{top_k}-s{seed}"
    )
    output = args.output_directory / f"{tag}.json"
    log = output.with_suffix(".log")
    command = [
      sys.executable,
      "scripts/transfer_modular_codebook.py",
      str(pair["target"]),
      "--target", "1",
      "--left-basis", ",".join(map(str, pair["left_basis"])),
      "--right-basis", ",".join(map(str, pair["right_basis"])),
      "--source-moduli", ",".join(map(str, sources)),
      "--choice-rank", str(rank),
      "--top-k", str(top_k),
      "--seed", str(seed),
      "--timeout", str(args.timeout),
      "--backend", "gurobi-separated",
      "--output", str(output),
    ]
    with log.open("wb") as stream:
      completed = subprocess.run(
        command,
        cwd=ROOT,
        env=environment,
        stdout=stream,
        stderr=subprocess.STDOUT,
        check=False,
      )
    payload = (
      json.loads(output.read_text(encoding="utf-8"))
      if output.exists() else {"status": "process_failure"}
    )
    coefficients = tuple(payload.get("coefficients", ()))
    return {
      "tag": tag,
      "source_kind": source_kind,
      "sources": list(sources),
      "target": pair["target"],
      "variables": pair["variables"],
      "choice_rank": rank,
      "top_k": top_k,
      "seed": seed,
      "status": payload.get("status"),
      "maximum_absolute_coefficient": max(
        map(abs, coefficients), default=None
      ),
      "returncode": completed.returncode,
      "output": output.as_posix(),
    }

  manifest = args.output_directory / "manifest.json"
  records = []
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = {pool.submit(run, job): job for job in jobs}
    for future in as_completed(futures):
      record = future.result()
      records.append(record)
      payload = {
        "format": "cryptoqubo.prime-codebook-transfer-ladder.v1",
        "cache": args.cache.as_posix(),
        "pairs": pairs,
        "jobs": len(jobs),
        "completed": sorted(records, key=lambda row: row["tag"]),
        "status_counts": dict(sorted(Counter(
          row["status"] for row in records
        ).items())),
        "target_status_counts": {
          str(target): dict(sorted(Counter(
            row["status"] for row in records
            if row["target"] == target
          ).items()))
          for target in sorted({row["target"] for row in records})
        },
      }
      temporary = manifest.with_suffix(".json.tmp")
      temporary.write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8"
      )
      temporary.replace(manifest)
      print(json.dumps(record), flush=True)


if __name__ == "__main__":
  main()
