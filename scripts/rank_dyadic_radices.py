#!/usr/bin/env python3
"""Rank gap-free radices by closeness to a repeated-one dyadic chain."""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import gap_free_subset_sum_bases


def dyadic_deviation(basis: tuple[int, ...]) -> Fraction:
  """Return an exact scale-normalized deviation from a doubling tail.

  The leading run of unit weights is left free.  The remaining weights are
  compared with the geometric sequence ``s, 2s, ..., 2**(m-1)s``, where the
  scale ``s`` is fixed by the radix's total weight.  Smaller is better.
  """
  leading = 0
  while leading < len(basis) and basis[leading] == 1:
    leading += 1
  tail = basis[leading:]
  if not tail:
    return Fraction(0)
  residual = sum(basis) - leading
  denominator = (1 << len(tail)) - 1
  score = Fraction(0)
  for index, weight in enumerate(tail):
    expected = Fraction(residual * (1 << index), denominator)
    score += (weight - expected) ** 2 / expected
  return score


def rank_dyadic_radices(
  modulus: int,
  width: int,
  *,
  limit: int = 32,
  total_offsets: tuple[int, ...] = (0,),
) -> tuple[dict, ...]:
  if modulus < 2 or width < 1 or limit < 1:
    raise ValueError("modulus, width, and limit must be positive")
  candidates = []
  for offset in total_offsets:
    total = modulus + offset
    if total < 1 or total > (1 << width) - 1:
      continue
    for basis in gap_free_subset_sum_bases(total, width):
      deviation = dyadic_deviation(basis)
      candidates.append((deviation, basis, total))
  candidates.sort(key=lambda item: (item[0], item[1], item[2]))
  return tuple({
    "basis": list(basis),
    "total": total,
    "leading_ones": next(
      (index for index, weight in enumerate(basis) if weight != 1),
      len(basis),
    ),
    "dyadic_deviation_numerator": deviation.numerator,
    "dyadic_deviation_denominator": deviation.denominator,
    "dyadic_deviation": float(deviation),
  } for deviation, basis, total in candidates[:limit])


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--width", type=int, required=True)
  parser.add_argument("--limit", type=int, default=32)
  parser.add_argument(
    "--total-offsets", default="0",
    help="comma-separated offsets from the modulus (for example 0,-1)",
  )
  parser.add_argument("--output", type=Path)
  parser.add_argument(
    "--basis-list", action="store_true",
    help="write the JSON array format accepted by the basis-pair scanner",
  )
  args = parser.parse_args()
  offsets = tuple(int(value) for value in args.total_offsets.split(","))
  ranked = rank_dyadic_radices(
    args.modulus, args.width, limit=args.limit, total_offsets=offsets
  )
  payload = (
    [record["basis"] for record in ranked]
    if args.basis_list else {
      "format": "cryptoqubo.dyadic-radix-ranking.v1",
      "modulus": args.modulus,
      "width": args.width,
      "total_offsets": offsets,
      "radices": ranked,
    }
  )
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()
