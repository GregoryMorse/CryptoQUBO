#!/usr/bin/env python3
"""Analyze the Mahler expansion behind the normalized unit-log interface.

For ``1 + 4*z = 5**e (mod 2**(w+2))``, the inverse map is

  z = sum(4**(k-1) * binomial(e, k), k >= 1)  (mod 2**w).

Only ``k <= floor((w+1)/2)`` can contribute.  Consequently a new Boolean
coordinate term enters exactly at odd widths.  This script verifies the
truncated identity exhaustively and records the integer carry ranges of the
binary addition, providing semantic data for compact QUBO state searches.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path


def contributing_terms(width: int) -> tuple[int, ...]:
  if width < 1:
    raise ValueError("width must be positive")
  return tuple(range(1, (width + 1) // 2 + 1))


def mahler_unit_power(exponent: int, width: int) -> int:
  modulus = 1 << width
  return sum(
    (4 ** (order - 1)) * math.comb(exponent, order)
    for order in contributing_terms(width)
  ) % modulus


def direct_unit_power(exponent: int, width: int) -> int:
  lifted_modulus = 1 << (width + 2)
  return ((pow(5, exponent, lifted_modulus) - 1) // 4) % (1 << width)


def addition_carries(exponent: int, width: int) -> tuple[int, ...]:
  """Return carries after each bit of the truncated Mahler-term addition."""
  carry = 0
  carries = []
  for bit in range(width):
    column = carry
    for order in contributing_terms(width):
      shift = 2 * (order - 1)
      if bit >= shift:
        column += (math.comb(exponent, order) >> (bit - shift)) & 1
    carry = column // 2
    carries.append(carry)
  return tuple(carries)


def analyze(maximum_width: int) -> dict[str, object]:
  records = []
  for width in range(1, maximum_width + 1):
    for exponent in range(1 << width):
      if mahler_unit_power(exponent, width) != direct_unit_power(
          exponent, width
      ):
        raise AssertionError(
          f"Mahler identity failed at width={width}, e={exponent}"
        )
    carry_ranges = []
    for bit in range(width):
      values = sorted({
        addition_carries(exponent, width)[bit]
        for exponent in range(1 << width)
      })
      carry_ranges.append(values)
    newest = contributing_terms(width)[-1]
    lucas_bits = [
      bit for bit in range(newest.bit_length())
      if newest & (1 << bit)
    ]
    records.append({
      "width": width,
      "modular_exponent": width + 2,
      "orders": list(contributing_terms(width)),
      "new_term_boundary": width % 2 == 1,
      "highest_term": {
        "order": newest,
        "power_of_two_coefficient": 2 * (newest - 1),
        "parity_monomial_exponent_bits": lucas_bits,
      },
      "carry_ranges_after_bits": carry_ranges,
    })
  return {
    "identity": (
      "z = sum_k 4^(k-1)*binomial(e,k) mod 2^w, "
      "where 1+4z = 5^e mod 2^(w+2)"
    ),
    "records": records,
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--maximum-width", type=int, default=10)
  parser.add_argument(
    "--output",
    type=Path,
    default=Path("research_results/power_two_unit_log_mahler.json"),
  )
  args = parser.parse_args()
  if not 1 <= args.maximum_width <= 16:
    parser.error("require 1 <= maximum width <= 16")
  result = analyze(args.maximum_width)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps(result, indent=2) + "\n", encoding="utf-8"
  )
  print(json.dumps(result))


if __name__ == "__main__":
  main()
