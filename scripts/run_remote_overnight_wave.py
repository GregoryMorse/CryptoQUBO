#!/usr/bin/env python3
"""Run a second, structurally diverse modular-QUBO wave overnight."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.rank_complement_radices import (
  rank_symmetric_complement_radices,
)
from scripts.run_remote_discovery_wave import (
  complement_prime,
  normalized_product,
  normalized_square,
  run,
)


RESULTS = (
  ROOT / "research_results" / "fixed_modular_qubo" / "discovery_wave"
)


def priority_jobs() -> list[tuple[str, list[str], Path]]:
  binary_7 = (1, 2, 4, 8, 16, 32, 64)
  radix_81_a = (1, 1, 1, 1, 2, 5, 10, 20, 40)
  radix_81_b = (1, 1, 1, 1, 3, 6, 8, 20, 40)
  radix_81_c = (1, 1, 1, 2, 4, 8, 16, 16, 32)
  result = [
    # Start eight diverse high-value models immediately.
    normalized_product(
      "overnight-n81-k3-binary-a0-s1001",
      81, 3, binary_7, binary_7, 0, 1001,
    ),
    normalized_product(
      "overnight-n81-k3-binary-a1-s1003",
      81, 3, binary_7, binary_7, 1, 1003,
    ),
    normalized_product(
      "overnight-n81-k9-a-c-a0-s1007",
      81, 9, radix_81_a, radix_81_c, 0, 1007,
    ),
    normalized_product(
      "overnight-n81-k9-binary-a2-free-s1009",
      81, 9, binary_7, binary_7, 2, 1009,
    ),
    normalized_product(
      "overnight-n128-k2-a1-s1013",
      128, 2, binary_7, binary_7, 1, 1013,
    ),
    normalized_product(
      "overnight-n128-k4-a2-free-s1019",
      128, 4, binary_7, binary_7, 2, 1019,
    ),
    normalized_product(
      "overnight-n128-k8-a2-free-s1021",
      128, 8, binary_7, binary_7, 2, 1021,
    ),
    normalized_square(
      "overnight-square-n29-alt-a2-s1031",
      29,
      (1, 1, 1, 4, 7, 14),
      (5, 7, 13, 15, 18),
      2,
      1031,
    ),
    # These fill freed slots after the first completions.
    normalized_product(
      "overnight-n128-k16-a3-free-s1033",
      128, 16, binary_7, binary_7, 3, 1033,
    ),
    normalized_product(
      "overnight-n128-k2-a2-free-s1039",
      128, 2, binary_7, binary_7, 2, 1039,
    ),
    normalized_product(
      "overnight-n81-k9-b-c-a1-s1049",
      81, 9, radix_81_b, radix_81_c, 1, 1049,
    ),
    normalized_square(
      "overnight-square-n29-alt-a1-s1051",
      29,
      (1, 1, 1, 4, 7, 14),
      (5, 7, 13, 15, 18),
      1,
      1051,
    ),
    normalized_square(
      "overnight-square-n37-top-a2-s1061",
      37,
      (1, 2, 4, 4, 10, 15),
      (2, 2, 7, 7, 25, 31),
      2,
      1061,
    ),
  ]

  return result


def frontier_jobs() -> list[tuple[str, list[str], Path]]:
  """Rank and construct the lower-priority prime-frontier queue."""
  result = []
  # Complement walks scale mainly by independent restarts, so broaden the
  # prime frontier while the selector MILPs consume the parallel cores.
  for modulus, seed in zip(
      (79, 83, 89, 97, 101, 103, 107, 109, 113),
      (70079, 70083, 70089, 70097, 70101, 70103, 70107, 70109, 70113),
  ):
    ranked = rank_symmetric_complement_radices(
      modulus, 8, 8, target=1
    )
    bases = [basis for _score, basis in ranked]
    result.append(complement_prime(
      modulus, bases[0], bases[1], seed
    ))
    result.append(complement_prime(
      modulus, bases[0], bases[0], seed + 1000
    ))

  # Direct normalized searches explore different codebook geometry than the
  # alternating complement heuristic at the two nearest primes.
  for modulus, seed in ((71, 11071), (73, 11073)):
    ranked = rank_symmetric_complement_radices(
      modulus, 8, 4, target=1
    )
    bases = [basis for _score, basis in ranked]
    result.append(normalized_product(
      f"overnight-prime-n{modulus}-normalized-s{seed}",
      modulus, 1, bases[0], bases[1], 0, seed,
    ))
  return result


def jobs() -> list[tuple[str, list[str], Path]]:
  """Return the complete wave, primarily for inspection and tests."""
  return [*priority_jobs(), *frontier_jobs()]


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--workers", type=int, default=8)
  args = parser.parse_args()
  if not 1 <= args.workers <= 10:
    parser.error("workers must be between one and ten")
  RESULTS.mkdir(parents=True, exist_ok=True)
  completed = []
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    # Submit the evidence-backed 81/128/square jobs before spending a minute
    # ranking the broader prime queue. They run while ranking proceeds.
    futures = {
      pool.submit(run, job): job[0] for job in priority_jobs()
    }
    for job in frontier_jobs():
      futures[pool.submit(run, job)] = job[0]
    for future in as_completed(futures):
      record = future.result()
      completed.append(record)
      print(json.dumps(record), flush=True)
  summary = {"jobs": len(completed), "results": completed}
  temporary = RESULTS / "overnight-summary.json.tmp"
  temporary.write_text(
    json.dumps(summary, indent=2) + "\n", encoding="utf-8"
  )
  temporary.replace(RESULTS / "overnight-summary.json")


if __name__ == "__main__":
  main()
