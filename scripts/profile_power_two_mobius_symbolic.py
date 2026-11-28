#!/usr/bin/env python3
"""Profile inverse-Möbius support without a dense Boolean truth table.

For

  f(x_0, ..., x_{r-2}) =
      (1 + sum(2**(i + 1) * x_i))**-1 mod 2**r,

the Möbius coefficient of a monomial S is its mixed finite difference.
Every term in that difference is divisible 2-adically by

  product(2**(i + 1) for i in S).

Consequently the coefficient vanishes modulo 2**r whenever
``sum(i + 1 for i in S) >= r``.  Enumerating the remaining distinct-part
partitions is dramatically smaller than materializing all ``2**(r - 1)``
Boolean inputs.  The finite differences below are still exact, not a bound.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import time


def _candidate_masks(exponent: int) -> list[int]:
  """Enumerate every monomial not eliminated by its 2-adic valuation."""
  candidates: list[int] = []

  def visit(next_weight: int, valuation: int, mask: int) -> None:
    candidates.append(mask)
    for weight in range(next_weight, exponent - valuation):
      visit(
        weight + 1,
        valuation + weight,
        mask | (1 << (weight - 1)),
      )

  visit(1, 0, 0)
  return candidates


def profile(exponent: int) -> dict[str, object]:
  """Return the exact sparse inverse-Möbius support modulo ``2**exponent``."""
  if exponent < 2:
    raise ValueError("exponent must be at least two")
  started = time.perf_counter()
  modulus = 1 << exponent
  candidates = _candidate_masks(exponent)
  inverse = {
    mask: pow(1 + 2 * mask, -1, modulus)
    for mask in candidates
  }
  support: list[int] = []
  histogram: Counter[int] = Counter()
  maximum_coefficient = 0
  finite_difference_terms = 0
  for mask in candidates:
    degree = mask.bit_count()
    coefficient = 0
    subset = mask
    while True:
      value = inverse[subset]
      coefficient += (
        -value
        if (degree - subset.bit_count()) & 1
        else value
      )
      finite_difference_terms += 1
      if subset == 0:
        break
      subset = (subset - 1) & mask
    coefficient %= modulus
    if coefficient:
      support.append(mask)
      histogram[degree] += 1
      maximum_coefficient = max(maximum_coefficient, coefficient)

  support_set = set(support)
  disconnected = tuple(
    monomial
    for monomial in support
    if (
      monomial.bit_count() >= 2
      and not any(
        monomial ^ (1 << bit) in support_set
        for bit in range(exponent - 1)
        if monomial & (1 << bit)
      )
    )
  )
  return {
    "exponent": exponent,
    "modulus_bits": exponent,
    "method": "sparse_exact_finite_differences",
    "dense_truth_table_values_avoided": 1 << (exponent - 1),
    "valuation_candidates": len(candidates),
    "finite_difference_terms": finite_difference_terms,
    "support": len(support),
    "maximum_degree": max(histogram),
    "degree_histogram": {
      str(degree): histogram[degree] for degree in sorted(histogram)
    },
    "downward_connected": not disconnected,
    "disconnected_count": len(disconnected),
    "raw_aux0_qubo_variables": (
      len(support) + exponent if not disconnected else None
    ),
    "raw_maximum_radix_coefficient": maximum_coefficient,
    "seconds": time.perf_counter() - started,
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--minimum-exponent", type=int, default=9)
  parser.add_argument("--maximum-exponent", type=int, default=50)
  parser.add_argument(
    "--output",
    type=Path,
    default=Path(
      "research_results/power_two_mobius_symbolic_scaling.json"
    ),
  )
  args = parser.parse_args()
  if (
      args.minimum_exponent < 2
      or args.maximum_exponent < args.minimum_exponent
  ):
    parser.error("require 2 <= minimum <= maximum")
  records = []
  for exponent in range(
      args.minimum_exponent, args.maximum_exponent + 1
  ):
    record = profile(exponent)
    records.append(record)
    print(json.dumps(record), flush=True)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps(records, indent=2) + "\n", encoding="utf-8"
  )


if __name__ == "__main__":
  main()
