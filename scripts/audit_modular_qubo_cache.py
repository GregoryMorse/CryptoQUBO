#!/usr/bin/env python3
"""Report fixed-product and modular-square gaps in the verified JSON cache."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sympy import divisors, primerange

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache


def cache_gap_report(
    cache: Path, limit: int, *, max_coefficient: int | None = None
) -> dict:
  if limit < 2:
    raise ValueError("limit must be at least two")
  entries = load_modular_cache(cache)
  fixed = {
    (modulus, target)
    for modulus, target, square in entries
    if not square
  }
  squares = {
    modulus for modulus, target, square in entries
    if square and target == -1
  }
  primes = tuple(primerange(2, limit + 1))
  fixed_by_modulus = {
    modulus: sorted(
      target
      for cached_modulus, target in fixed
      if cached_modulus == modulus
    )
    for modulus in sorted({modulus for modulus, _target in fixed})
  }
  incomplete_classes = {}
  for modulus in sorted({
      modulus for modulus, _target in fixed if modulus <= limit
  }):
    expected = {0, *(divisors(modulus)[:-1])}
    missing = sorted(expected - set(fixed_by_modulus[modulus]))
    if missing:
      incomplete_classes[modulus] = missing
  coefficient_records = []
  for (modulus, target, square), entry in entries.items():
    coefficients = tuple(entry[6])
    coefficient_records.append({
      "modulus": modulus,
      "target": target,
      "square": square,
      "variables": int(entry[0]) + int(entry[1]) + len(entry[4]),
      "auxiliaries": len(entry[7]),
      "maximum_absolute": max(map(abs, coefficients), default=0),
      "nonzero": sum(value != 0 for value in coefficients),
    })
  coefficient_records.sort(
    key=lambda record: (
      -record["maximum_absolute"],
      record["modulus"],
      record["target"],
      record["square"],
    )
  )
  coefficient_offenders = (
    [] if max_coefficient is None else [
      record for record in coefficient_records
      if record["maximum_absolute"] > max_coefficient
    ]
  )
  return {
    "cache": str(cache),
    "limit": limit,
    "entry_count": len(entries),
    "fixed_product_entry_count": len(fixed),
    "square_entry_count": len(squares),
    "cached_square_moduli": sorted(squares),
    "missing_unit_primes": [
      prime for prime in primes if (prime, 1) not in fixed
    ],
    "missing_square_primes": [
      prime for prime in primes if prime not in squares
    ],
    "missing_normalized_classes": incomplete_classes,
    "largest_coefficient_entries": coefficient_records[:10],
    "coefficient_quality_limit": max_coefficient,
    "coefficient_quality_offenders": coefficient_offenders,
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--limit", type=int, default=128)
  parser.add_argument(
    "--max-coefficient",
    type=int,
    help="report every cache entry exceeding this absolute coefficient",
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.max_coefficient is not None and args.max_coefficient < 0:
    raise ValueError("maximum coefficient limit must be nonnegative")
  report = cache_gap_report(
    args.cache, args.limit, max_coefficient=args.max_coefficient
  )
  text = json.dumps(report, indent=2) + "\n"
  if args.output:
    args.output.write_text(text, encoding="utf-8")
  print(text, end="")


if __name__ == "__main__":
  main()
