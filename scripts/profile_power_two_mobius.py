#!/usr/bin/env python3
"""Profile inverse-Möbius support modulo powers of two with packed arrays."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import time

import numpy as np


def profile(exponent: int) -> dict[str, object]:
  """Return exact support and DAG properties for inversion modulo 2**r."""
  if exponent < 2 or exponent > 63:
    raise ValueError("packed uint64 profiling requires 2 <= exponent <= 63")
  started = time.perf_counter()
  size = 1 << (exponent - 1)
  mask = np.uint64((1 << exponent) - 1)
  odd = np.arange(size, dtype=np.uint64)
  odd *= np.uint64(2)
  odd += np.uint64(1)
  inverse = np.ones(size, dtype=np.uint64)
  # Newton/Hensel inversion doubles the number of correct low bits each
  # round. uint64 overflow is itself reduction modulo 2**64; the explicit
  # mask narrows that to the requested exponent.
  precision = 1
  while precision < exponent:
    inverse *= np.uint64(2) - odd * inverse
    inverse &= mask
    precision *= 2
  del odd

  for bit in range(exponent - 1):
    half = 1 << bit
    rows = inverse.reshape(-1, 2 * half)
    rows[:, half:] -= rows[:, :half]
    rows[:, half:] &= mask

  support_array = np.flatnonzero(inverse)
  support = tuple(map(int, support_array))
  histogram = Counter(value.bit_count() for value in support)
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
  coefficients = inverse[support_array]
  maximum_coefficient = (
    int(coefficients.max(initial=np.uint64(0)))
    if len(coefficients) else 0
  )
  return {
    "exponent": exponent,
    "modulus_bits": exponent,
    "truth_table_values": size,
    "working_array_bytes": int(inverse.nbytes),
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
  parser.add_argument("--maximum-exponent", type=int, default=26)
  parser.add_argument(
    "--output",
    type=Path,
    default=Path(
      "research_results/power_two_mobius_scaling_20260728.json"
    ),
  )
  args = parser.parse_args()
  if (
      args.minimum_exponent < 2
      or args.maximum_exponent < args.minimum_exponent
      or args.maximum_exponent > 63
  ):
    parser.error("require 2 <= minimum <= maximum <= 63")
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
