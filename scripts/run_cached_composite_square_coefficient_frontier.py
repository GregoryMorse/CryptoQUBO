#!/usr/bin/env python3
"""Fully polish cached modular-square leaves in increasing modulus order."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache


def is_prime(value: int) -> bool:
  if value < 2:
    return False
  if value % 2 == 0:
    return value == 2
  return all(value % divisor for divisor in range(3, math.isqrt(value) + 1, 2))


def quality(coefficients) -> tuple[int, int, int]:
  values = tuple(map(int, coefficients))
  return (
    max(map(abs, values), default=0),
    sum(value != 0 for value in values),
    sum(map(abs, values)),
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--output", type=Path, required=True)
  parser.add_argument("--workers", type=int, default=12)
  parser.add_argument("--threads", type=int, default=2)
  parser.add_argument("--timeout", type=float, default=300)
  parser.add_argument("--resume", action="store_true")
  parser.add_argument(
    "--include-primes", action="store_true",
    help="polish every cached square rather than composites only",
  )
  args = parser.parse_args()
  if min(args.workers, args.threads) <= 0 or args.timeout <= 0:
    parser.error("workers, threads, and timeout must be positive")

  args.output.mkdir(parents=True, exist_ok=True)
  cache = load_modular_cache(args.cache)
  jobs = []
  for (modulus, _target, square), entry in sorted(cache.items()):
    if not square or (is_prime(modulus) and not args.include_primes):
      continue
    output = args.output / f"square_n{modulus}_full_lex.json"
    row = {
      "modulus": modulus,
      "auxiliary_bits": len(entry[7]),
      "before": quality(entry[6]),
      "output": str(output),
    }
    if args.resume and output.exists():
      try:
        payload = json.loads(output.read_text(encoding="utf-8"))
        if payload.get("status") == "sat" and payload.get("coefficients"):
          row["status"] = "resumed"
          jobs.append((None, row))
          continue
      except (OSError, ValueError):
        pass
    command = [
      sys.executable, "scripts/polish_cached_modular_leaf.py", str(modulus),
      "--mode", "square", "--cache", str(args.cache),
      "--timeout", str(args.timeout), "--threads", str(args.threads),
      "--seed", str(modulus * 1000 + 997), "--full",
      "--output", str(output),
    ]
    jobs.append(((command, output.with_suffix(".log")), row))
  jobs.sort(key=lambda item: item[1]["modulus"])

  def run(item):
    task, row = item
    if task is None:
      return row
    command, log = task
    with log.open("w", encoding="utf-8") as stream:
      completed = subprocess.run(
        command, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT,
        check=False,
      )
    row["returncode"] = completed.returncode
    row["status"] = "complete" if completed.returncode == 0 else "error"
    return row

  completed_rows = []
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = [pool.submit(run, item) for item in jobs]
    for future in as_completed(futures):
      row = future.result()
      completed_rows.append(row)
      print(json.dumps(row), flush=True)
  manifest = {
    "format": "cryptoqubo.square-coefficient-frontier.v2",
    "include_primes": args.include_primes,
    "completed": sorted(completed_rows, key=lambda row: row["modulus"]),
  }
  temporary = args.output / "manifest.json.tmp"
  temporary.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output / "manifest.json")


if __name__ == "__main__":
  main()
