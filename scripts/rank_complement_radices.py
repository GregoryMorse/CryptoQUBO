#!/usr/bin/env python3
"""Rank bounded complement radices before coefficient/codebook search.

For a radix whose positive weights sum to a multiple of ``n``, complementing
every bit negates the represented residue modulo ``n``.  For a unit target
modulo an odd prime, the simultaneous-complement quotient has one inverse-pair
group for each

    a = 1, ..., (p - 1) / 2.

If residue ``a`` has ``L[a]`` left representations and ``a**-1`` has
``R[a**-1]`` right representations, that group has their product many
candidate witnesses.  This script ranks radices by the lexicographic score

    (minimum group size, total group size, negative maximum group size).

Nonunit targets use the analogous complete semantic quotient.  The score is
only a codebook-flexibility heuristic; it is not a QUBO
feasibility test.  It is cheap, deterministic, and removes poor radices before
the alternating continuous-LP exposure search.
"""

from __future__ import annotations

import argparse
import heapq
import json
import math
from pathlib import Path
import sys
from typing import Sequence

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import gap_free_subset_sum_bases


def representation_counts(
    modulus: int, basis: Sequence[int]
) -> tuple[int, ...]:
  """Count Boolean subset representations of every residue."""
  counts = [0] * modulus
  counts[0] = 1
  for weight in basis:
    previous = tuple(counts)
    for residue, count in enumerate(previous):
      counts[(residue + weight) % modulus] += count
  return tuple(counts)


def complement_domain_score(
    modulus: int,
    left_counts: Sequence[int],
    right_counts: Sequence[int],
    target: int = 1,
) -> tuple[int, int, int]:
  """Return ``(weakest, total, -largest)`` complement-domain score.

  This also handles nonunit targets such as ``3`` and ``9`` modulo 81.
  Semantics are quotiented by simultaneous negation exactly as in
  :class:`ComplementInvariantCegar`.
  """
  target %= modulus
  semantics = {
    min((left, right), ((-left) % modulus, (-right) % modulus))
    for left in range(modulus)
    for right in range(modulus)
    if left * right % modulus == target
  }
  domains = tuple(
    left_counts[left] * right_counts[right]
    for left, right in semantics
  )
  if not domains:
    return 0, 0, 0
  return min(domains), sum(domains), -max(domains)


def geometric_complement_domain_score(
    modulus: int,
    left_counts: Sequence[int],
    right_counts: Sequence[int],
    target: int = 1,
) -> tuple[int, int, int, int]:
  """Rank the geometric mean of the semantic witness-domain sizes."""
  target %= modulus
  semantics = {
    min((left, right), ((-left) % modulus, (-right) % modulus))
    for left in range(modulus)
    for right in range(modulus)
    if left * right % modulus == target
  }
  domains = tuple(
    left_counts[left] * right_counts[right]
    for left, right in semantics
  )
  if not domains or any(domain <= 0 for domain in domains):
    return -1, 0, 0, 0
  return (
    round(sum(math.log2(domain) for domain in domains) * 1_000_000),
    min(domains),
    sum(domains),
    -max(domains),
  )


def rank_symmetric_complement_radices(
    modulus: int,
    width: int,
    limit: int = 20,
    *,
    target: int = 1,
    maximum_sum_multiple: int = 1,
    ordering: str = "weakest",
) -> tuple[tuple[tuple[int, ...], tuple[int, ...]], ...]:
  """Return the highest-scoring symmetric complement radices.

  Only the best ``limit`` candidates are retained, so the memory use is
  ``O(limit)`` even when hundreds of thousands of gap-free bases are tested.
  The default searches radices summing exactly to the modulus.  Larger
  multiples can be requested without weakening the complement proof.
  """
  if modulus < 3:
    raise ValueError("the complement radix search needs modulus >= 3")
  if width < 1 or limit < 1:
    raise ValueError("width and limit must be positive")
  if maximum_sum_multiple < 1:
    raise ValueError("maximum_sum_multiple must be positive")
  if ordering not in {"weakest", "geometric"}:
    raise ValueError("ordering must be 'weakest' or 'geometric'")
  ranked: list[tuple[tuple[int, ...], tuple[int, ...]]] = []
  maximum_total = (1 << width) - 1
  for multiple in range(1, maximum_sum_multiple + 1):
    total = multiple * modulus
    if total > maximum_total:
      break
    for basis in gap_free_subset_sum_bases(total, width):
      # A zero residue weight wastes a Boolean variable and makes the
      # representation-count heuristic artificially optimistic.
      if any(weight % modulus == 0 for weight in basis):
        continue
      counts = representation_counts(modulus, basis)
      score = (
        geometric_complement_domain_score(
          modulus, counts, counts, target=target
        )
        if ordering == "geometric" else
        complement_domain_score(modulus, counts, counts, target=target)
      )
      candidate = (score, basis)
      if len(ranked) < limit:
        heapq.heappush(ranked, candidate)
      elif candidate > ranked[0]:
        heapq.heapreplace(ranked, candidate)
  return tuple(sorted(ranked, reverse=True))


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--width", type=int, required=True)
  parser.add_argument("--limit", type=int, default=20)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--maximum-sum-multiple", type=int, default=1)
  parser.add_argument(
    "--ordering", choices=("weakest", "geometric"), default="weakest"
  )
  args = parser.parse_args()
  ranked = rank_symmetric_complement_radices(
    args.modulus,
    args.width,
    args.limit,
    target=args.target,
    maximum_sum_multiple=args.maximum_sum_multiple,
    ordering=args.ordering,
  )
  print(json.dumps({
    "modulus": args.modulus,
    "width": args.width,
    "ordering": args.ordering,
    "score": (
      [
        "sum_log2_domains_x1e6", "minimum_domain", "total_domains",
        "negative_maximum",
      ]
      if args.ordering == "geometric" else
      ["minimum_domain", "total_domains", "negative_maximum"]
    ),
    "radices": [
      {"basis": list(basis), "domain_score": list(score)}
      for score, basis in ranked
    ],
  }))


if __name__ == "__main__":
  main()
