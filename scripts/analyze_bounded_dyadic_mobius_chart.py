#!/usr/bin/env python3
"""Measure an exact-width dyadic Mobius chart for direct factorization.

For two ``m``-bit odd factors, write one factor as

  x = 2**(m - 1) + 1 + sum(2**(i + 1) * b_i, i=0..m-3).

This is a non-circular chart: every Boolean word is already an exact-width
odd integer.  The other residue is ``y = N / x mod 2**(2*m)``.  This script
computes exact Mobius support for that inverse map and exact ANF support for
the output bits used by a generic range check.  It is a diagnostic, not a
factor-dependent QUBO synthesizer.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

from sympy import prevprime


def _integer_mobius(values: list[int], width: int) -> list[int]:
  result = list(values)
  for bit in range(width):
    coordinate = 1 << bit
    for mask in range(1 << width):
      if mask & coordinate:
        result[mask] -= result[mask ^ coordinate]
  return result


def _modular_mobius(
    values: list[int], width: int, modulus: int
) -> list[int]:
  result = list(values)
  for bit in range(width):
    coordinate = 1 << bit
    for mask in range(1 << width):
      if mask & coordinate:
        result[mask] = (
          result[mask] - result[mask ^ coordinate]
        ) % modulus
  return result


def _gf2_anf(values: list[int], width: int) -> list[int]:
  result = list(values)
  for bit in range(width):
    coordinate = 1 << bit
    for mask in range(1 << width):
      if mask & coordinate:
        result[mask] ^= result[mask ^ coordinate]
  return result


def _support_summary(coefficients: list[int]) -> dict[str, object]:
  support = [mask for mask, value in enumerate(coefficients) if value]
  histogram: dict[str, int] = {}
  for mask in support:
    degree = str(mask.bit_count())
    histogram[degree] = histogram.get(degree, 0) + 1
  return {
    "support": len(support),
    "nonlinear_support": sum(mask.bit_count() >= 2 for mask in support),
    "maximum_degree": max((mask.bit_count() for mask in support), default=0),
    "degree_histogram": histogram,
  }


def analyze(factor_bits: int) -> dict[str, object]:
  if factor_bits < 3:
    raise ValueError("factor_bits must be at least three")
  started = time.perf_counter()
  first = int(prevprime(1 << factor_bits))
  second = int(prevprime(first))
  target = first * second
  exponent = 2 * factor_bits
  modulus = 1 << exponent
  free = factor_bits - 2
  offset = (1 << (factor_bits - 1)) + 1
  xs = [
    offset + sum(
      1 << (bit + 1)
      for bit in range(free) if mask & (1 << bit)
    )
    for mask in range(1 << free)
  ]
  ys = [target * pow(x, -1, modulus) % modulus for x in xs]
  lower = 1 << (factor_bits - 1)
  upper = 1 << factor_bits
  valid = [lower <= y < upper for y in ys]

  inverse_coefficients = _modular_mobius(ys, free, modulus)
  inverse = _support_summary(inverse_coefficients)
  inverse["maximum_coefficient_residue"] = max(
    inverse_coefficients, default=0
  )

  # A generic range adapter only needs output bit m-1 to be one and output
  # bits m..2m-1 to be zero.  Report the exact ANF complexity of those bits.
  range_bits: list[dict[str, object]] = []
  union_support: set[int] = set()
  for output_bit in range(factor_bits - 1, exponent):
    anf = _gf2_anf(
      [(value >> output_bit) & 1 for value in ys], free
    )
    summary = _support_summary(anf)
    support = {mask for mask, value in enumerate(anf) if value}
    union_support.update(support)
    range_bits.append({"output_bit": output_bit, **summary})

  # This factor-specific predicate is reported only as a warning diagnostic:
  # synthesizing it directly can discover the factors and is not a compiler.
  valid_indicator = _integer_mobius(
    [int(value) for value in valid], free
  )
  valid_summary = _support_summary(valid_indicator)
  return {
    "factor_bits": factor_bits,
    "modulus_exponent": exponent,
    "target": target,
    "factors_used_for_diagnostic": [first, second],
    "free_chart_bits": free,
    "chart_states": 1 << free,
    "valid_in_band_states": sum(valid),
    "valid_x_values": [x for x, keep in zip(xs, valid) if keep],
    "inverse_mobius": inverse,
    "generic_range_output_bits": range_bits,
    "generic_range_anf_union_support": len(union_support),
    "generic_range_anf_union_nonlinear_support": sum(
      mask.bit_count() >= 2 for mask in union_support
    ),
    "factor_specific_validity_indicator": valid_summary,
    "seconds": time.perf_counter() - started,
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--minimum-factor-bits", type=int, default=4)
  parser.add_argument("--maximum-factor-bits", type=int, default=12)
  parser.add_argument(
    "--output",
    type=Path,
    default=Path(
      "research_results/dwave_mobius_range_filter/"
      "bounded_exact_width_chart.json"
    ),
  )
  args = parser.parse_args()
  if not 3 <= args.minimum_factor_bits <= args.maximum_factor_bits:
    parser.error("require 3 <= minimum <= maximum")
  records = [
    analyze(bits)
    for bits in range(
      args.minimum_factor_bits, args.maximum_factor_bits + 1
    )
  ]
  payload = {
    "schema": "cryptoqubo.bounded-dyadic-mobius-chart.v1",
    "scope": (
      "Non-circular exact-width chart diagnostic. Factor-specific validity "
      "support is not a construction and must not be used as one."
    ),
    "records": records,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )
  print(
    "bits states inverse_nl range_union_nl valid_states seconds",
    flush=True,
  )
  for row in records:
    print(
      row["factor_bits"],
      row["chart_states"],
      row["inverse_mobius"]["nonlinear_support"],
      row["generic_range_anf_union_nonlinear_support"],
      row["valid_in_band_states"],
      f"{row['seconds']:.4f}",
      flush=True,
    )


if __name__ == "__main__":
  main()
