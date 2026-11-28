#!/usr/bin/env python3
"""Rank compact boundary radices by closeness to a doubling chain."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.scan_modular_basis_pair_catalog import parse_basis_list


def doubling_defect(basis: tuple[int, ...]) -> tuple:
  """Return a deterministic ascending score for a gap-free radix."""
  defects = tuple(
    1 + sum(basis[:index]) - weight
    for index, weight in enumerate(basis) if index
  )
  return (
    sum(value * value for value in defects),
    sum(defects),
    max(defects, default=0),
    defects,
    basis,
  )


def quotient_remainder_radices(
    modulus: int, width: int
) -> list[tuple[int, ...]]:
  """Construct exact-sum unary-remainder/binary-quotient radices.

  ``d-1`` unit digits encode a remainder modulo ``d``.  Extra unit digits
  expose defect state.  The remaining digits follow ``d, 2d, 4d, ...`` and
  the final digit absorbs the difference needed to make the total exactly
  ``modulus``.  Sorting also admits a positive terminal defect that falls
  inside the doubling chain (for example the repeated 6 in a p=53 seed).
  """
  if modulus < 2 or width < 1:
    return []
  result = set()
  for scale in range(2, modulus + 1):
    for unit_count in range(scale - 1, width):
      high_count = width - unit_count
      fixed = [
        scale * (1 << index) for index in range(max(0, high_count - 1))
      ]
      terminal = modulus - unit_count - sum(fixed)
      if terminal <= 0:
        continue
      basis = tuple(sorted([1] * unit_count + fixed + [terminal]))
      if len(basis) != width or sum(basis) != modulus:
        continue
      if all(
          weight <= 1 + sum(basis[:index])
          for index, weight in enumerate(basis)
      ):
        result.add(basis)
  return sorted(result, key=doubling_defect)


def geometric_radix_shortlist(
    modulus: int,
    width: int,
    limit: int,
    *,
    exact_sum: bool = False,
    prioritize_quotient_remainder: bool = False,
) -> list[tuple[int, ...]]:
  """Return the best boundary near-doubling radices."""
  bases = parse_basis_list(
    None, modulus, width, "boundary", (0, 1)
  )
  if exact_sum:
    bases = [basis for basis in bases if sum(basis) == modulus]
  ranked = sorted(bases, key=doubling_defect)
  if prioritize_quotient_remainder:
    available = set(bases)
    seeds = [
      basis for basis in quotient_remainder_radices(modulus, width)
      if basis in available
    ]
    seeded = set(seeds)
    ranked = seeds + [basis for basis in ranked if basis not in seeded]
  return ranked[:limit]


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--width", type=int, required=True)
  parser.add_argument("--limit", type=int, default=64)
  parser.add_argument(
    "--prioritize-quotient-remainder", action="store_true",
    help=("place unary-remainder/binary-quotient constructions before the "
          "generic near-doubling ranking"),
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  bases = parse_basis_list(
    None, args.modulus, args.width, "boundary", (0, 1)
  )
  ranked = geometric_radix_shortlist(
    args.modulus, args.width, args.limit,
    prioritize_quotient_remainder=args.prioritize_quotient_remainder,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps([list(basis) for basis in ranked]) + "\n",
    encoding="utf-8",
  )
  print(json.dumps({
    "modulus": args.modulus,
    "width": args.width,
    "available": len(bases),
    "retained": len(ranked),
    "first": list(ranked[0]) if ranked else None,
    "last_defect": list(doubling_defect(ranked[-1])[:-1]) if ranked else None,
  }))


if __name__ == "__main__":
  main()
