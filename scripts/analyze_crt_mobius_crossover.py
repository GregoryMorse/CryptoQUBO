#!/usr/bin/env python3
"""Measure CRT coverage and the power-of-two Möbius interface.

This is a structural analysis only.  It does not solve a factoring QUBO.
The exact finite-difference profile is deliberately capped at modest
exponents because the reference Möbius transform materializes 2**(r-1)
values.  Its output helps distinguish the compact verified r<=12 family
from an unsupported extrapolation to cryptographic exponents.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
import math
from pathlib import Path
import sys
import time

from sympy import primerange

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.factoring_qubo import (
  get_covering_primes,
  get_crt_modulus_cost,
)
from sat_qubo.modular_cache import load_modular_cache


def inverse_mobius_profile(exponent: int) -> dict[str, object]:
  """Return the exact standard-binary inverse support modulo 2**exponent."""
  modulus = 1 << exponent
  free_count = exponent - 1
  size = 1 << free_count
  values = [
    pow(
      1 + sum(
        ((mask >> bit) & 1) << (bit + 1)
        for bit in range(free_count)
      ),
      -1,
      modulus,
    )
    for mask in range(size)
  ]
  for bit in range(free_count):
    coordinate = 1 << bit
    for mask in range(size):
      if mask & coordinate:
        values[mask] = (
          values[mask] - values[mask ^ coordinate]
        ) % modulus
  histogram = Counter(
    mask.bit_count()
    for mask, coefficient in enumerate(values)
    if coefficient
  )
  return {
    "exponent": exponent,
    "truth_table_values": size,
    "support": sum(histogram.values()),
    "maximum_degree": max(histogram),
    "degree_histogram": {
      str(degree): histogram[degree] for degree in sorted(histogram)
    },
  }


def count_prime_cover(bits: int, primes: list[int]) -> dict[str, int]:
  accumulated = 0.0
  for count, prime in enumerate(primes, 1):
    accumulated += math.log2(prime)
    if accumulated > bits:
      return {"count": count, "boundary_prime": prime}
  raise ValueError("prime pool does not cover the requested bit count")


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument(
    "--coverage-bits",
    type=int,
    nargs="+",
    default=(256, 512, 1024, 2048, 4096),
  )
  parser.add_argument("--minimum-exponent", type=int, default=9)
  parser.add_argument("--maximum-exponent", type=int, default=20)
  parser.add_argument(
    "--output",
    type=Path,
    default=Path(
      "research_results/crt_mobius_crossover_20260728.json"
    ),
  )
  args = parser.parse_args()
  if (
      args.minimum_exponent < 2
      or args.maximum_exponent < args.minimum_exponent
      or args.maximum_exponent > 22
  ):
    parser.error("require 2 <= minimum <= maximum <= 22")

  catalog = load_modular_cache()
  unit_moduli = sorted({
    modulus
    for (modulus, target, square), _entry in catalog.items()
    if not square and target == 1
  })
  compact_lcm = math.lcm(*unit_moduli)
  primes = list(primerange(2, 4096))

  coverage = []
  for bits in args.coverage_bits:
    started = time.perf_counter()
    planned = get_covering_primes(1 << bits, target=1)
    coverage.append({
      "bits": bits,
      "consecutive_small_primes": count_prime_cover(bits, primes),
      "largest_primes_below_4096": count_prime_cover(
        bits, list(reversed(primes))
      ),
      "current_planner": {
        "blocks": len(planned),
        "coverage_bits": sum(math.log2(value) for value in planned),
        "largest_modulus": max(planned),
        "selected_power_of_two": next(
          (
            value for value in planned
            if value >= 2 and value & (value - 1) == 0
          ),
          None,
        ),
        "seconds": time.perf_counter() - started,
      },
    })

  interface = []
  for factor_bits in (64, 128, 256, 512, 1024):
    mobius = get_crt_modulus_cost(
      factor_bits, factor_bits, 1024, 1, 4
    )
    fallback = get_crt_modulus_cost(
      factor_bits, factor_bits, 1021, 1, 4
    )
    interface.append({
      "factor_bits_per_operand": factor_bits,
      "mobius_modulus_1024": mobius,
      "prime_modulus_1021": fallback,
      "auxiliary_saving": (
        fallback["auxiliary_variables"]
        - mobius["auxiliary_variables"]
      ),
      "quadratic_term_saving": (
        fallback["quadratic_terms"] - mobius["quadratic_terms"]
      ),
    })

  result = {
    "catalog": {
      "unit_moduli": unit_moduli,
      "unit_modulus_count": len(unit_moduli),
      "lcm_coverage_bits": math.log2(compact_lcm),
      "lcm_bit_length": compact_lcm.bit_length(),
      "coverage_with_generated_modulus_1024_bits": math.log2(
        math.lcm(compact_lcm, 1024)
      ),
    },
    "coverage": coverage,
    "power_two_interface": interface,
    "raw_inverse_mobius": [
      inverse_mobius_profile(exponent)
      for exponent in range(
        args.minimum_exponent, args.maximum_exponent + 1
      )
    ],
    "interpretation": {
      "modulus_1024_contributes_crt_bits": 10,
      "power_two_blocks_are_mutually_non_coprime": True,
      "flat_crt_is_currently_implemented": True,
      "recursive_crt_is_currently_implemented": False,
    },
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps(result, indent=2) + "\n", encoding="utf-8"
  )
  print(json.dumps(result, indent=2))


if __name__ == "__main__":
  main()
