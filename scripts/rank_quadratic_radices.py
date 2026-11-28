#!/usr/bin/env python3
"""Rank complement radices by degree-two representation geometry.

The inexpensive representation-count score in ``rank_complement_radices``
measures how many codewords are available for each semantic residue pair.
That is useful, but QUBOs only see Boolean monomials of degree at most two.
This script therefore applies a second score to a broad count-ranked
shortlist.  For every relevant residue fiber it computes the means of all
spin-linear and spin-pair features.  For a semantic Cartesian product
``R[left] x R[right]`` it then measures

* how many pair features are nonconstant; and
* the trace of their covariance, ``sum(1 - mean(feature)**2)``.

Large values mean that the codebook search can move in many degree-two
directions.  This is still a heuristic, not a feasibility test.  Its purpose
is to choose a small, geometrically diverse set of radices for exact or
exhaustively verified coefficient searches.
"""

from __future__ import annotations

import argparse
import heapq
import itertools
import json
from pathlib import Path
import sys
from typing import Sequence

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import gap_free_subset_sum_bases
from scripts.rank_complement_radices import (
  complement_domain_score,
  representation_counts,
)


def _fiber_spin_moments(
    modulus: int,
    basis: Sequence[int],
) -> tuple[
    tuple[int, ...],
    tuple[tuple[float, ...], ...],
    tuple[tuple[float, ...], ...],
]:
  """Return counts, spin means, and spin-pair means for every residue."""
  width = len(basis)
  pair_indices = tuple(itertools.combinations(range(width), 2))
  counts = [0] * modulus
  linear_sums = [[0] * width for _ in range(modulus)]
  pair_sums = [[0] * len(pair_indices) for _ in range(modulus)]
  for word in range(1 << width):
    bits = tuple((word >> index) & 1 for index in range(width))
    spins = tuple(2 * bit - 1 for bit in bits)
    residue = sum(
      weight * bit for weight, bit in zip(basis, bits)
    ) % modulus
    counts[residue] += 1
    for index, spin in enumerate(spins):
      linear_sums[residue][index] += spin
    for index, (first, second) in enumerate(pair_indices):
      pair_sums[residue][index] += spins[first] * spins[second]

  linear_means = []
  pair_means = []
  for residue, count in enumerate(counts):
    if count:
      linear_means.append(tuple(
        value / count for value in linear_sums[residue]
      ))
      pair_means.append(tuple(
        value / count for value in pair_sums[residue]
      ))
    else:
      linear_means.append(())
      pair_means.append(())
  return tuple(counts), tuple(linear_means), tuple(pair_means)


def quadratic_fiber_score(
    modulus: int,
    left_basis: Sequence[int],
    right_basis: Sequence[int] | None = None,
    *,
    target: int = 1,
) -> tuple[int, int, int, int]:
  """Score the weakest and total degree-two variability.

  The returned tuple is lexicographically maximized:

  ``(minimum nonconstant pair features, minimum covariance trace,
  total covariance trace, negative largest covariance trace)``.

  Traces are scaled by one million and rounded to stable integers.
  """
  if right_basis is None:
    right_basis = left_basis
  left = _fiber_spin_moments(modulus, left_basis)
  right = _fiber_spin_moments(modulus, right_basis)
  left_counts, left_linear, left_pairs = left
  right_counts, right_linear, right_pairs = right
  target %= modulus
  semantics = tuple(sorted({
    min((a, b), ((-a) % modulus, (-b) % modulus))
    for a in range(modulus)
    for b in range(modulus)
    if a * b % modulus == target
  }))
  traces: list[float] = []
  variable_counts: list[int] = []
  for left_residue, right_residue in semantics:
    if not left_counts[left_residue] or not right_counts[right_residue]:
      return 0, 0, 0, 0
    means = (
      left_pairs[left_residue]
      + right_pairs[right_residue]
      + tuple(
        left_mean * right_mean
        for left_mean in left_linear[left_residue]
        for right_mean in right_linear[right_residue]
      )
    )
    variable_counts.append(sum(abs(mean) < 1.0 for mean in means))
    traces.append(sum(1.0 - mean * mean for mean in means))
  scale = 1_000_000
  return (
    min(variable_counts, default=0),
    round(min(traces, default=0.0) * scale),
    round(sum(traces) * scale),
    -round(max(traces, default=0.0) * scale),
  )


def rank_quadratic_radices(
    modulus: int,
    width: int,
    *,
    target: int = 1,
    limit: int = 20,
    prefilter_limit: int = 5_000,
    maximum_sum_multiple: int = 1,
) -> tuple[dict, ...]:
  """Return a broad count-prefiltered, degree-two-ranked shortlist."""
  if modulus < 3:
    raise ValueError("modulus must be at least three")
  if width < 1 or limit < 1 or prefilter_limit < limit:
    raise ValueError("require width > 0 and prefilter_limit >= limit > 0")
  retained: list[
    tuple[tuple[int, int, int], tuple[int, ...]]
  ] = []
  tested = 0
  maximum_total = (1 << width) - 1
  for multiple in range(1, maximum_sum_multiple + 1):
    total = multiple * modulus
    if total > maximum_total:
      break
    for basis in gap_free_subset_sum_bases(total, width):
      if any(weight % modulus == 0 for weight in basis):
        continue
      tested += 1
      counts = representation_counts(modulus, basis)
      item = (
        complement_domain_score(
          modulus, counts, counts, target=target
        ),
        basis,
      )
      if len(retained) < prefilter_limit:
        heapq.heappush(retained, item)
      elif item > retained[0]:
        heapq.heapreplace(retained, item)

  ranked = []
  for representation_score, basis in retained:
    geometry_score = quadratic_fiber_score(
      modulus, basis, target=target
    )
    ranked.append((geometry_score, representation_score, basis))
  ranked.sort(reverse=True)
  return tuple({
    "basis": list(basis),
    "geometry_score": list(geometry_score),
    "representation_score": list(representation_score),
    "representation_rank_pool": len(retained),
    "bases_tested": tested,
  } for geometry_score, representation_score, basis in ranked[:limit])


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--width", type=int, required=True)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--limit", type=int, default=20)
  parser.add_argument("--prefilter-limit", type=int, default=5_000)
  parser.add_argument("--maximum-sum-multiple", type=int, default=1)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  radices = rank_quadratic_radices(
    args.modulus,
    args.width,
    target=args.target,
    limit=args.limit,
    prefilter_limit=args.prefilter_limit,
    maximum_sum_multiple=args.maximum_sum_multiple,
  )
  serialized = json.dumps({
    "modulus": args.modulus,
    "target": args.target % args.modulus,
    "width": args.width,
    "geometry_score": [
      "minimum_nonconstant_pair_features",
      "minimum_covariance_trace_x1e6",
      "total_covariance_trace_x1e6",
      "negative_maximum_covariance_trace_x1e6",
    ],
    "radices": radices,
  }) + "\n"
  if args.output is None:
    print(serialized, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(serialized, encoding="utf-8")


if __name__ == "__main__":
  main()
