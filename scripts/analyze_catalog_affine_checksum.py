#!/usr/bin/env python3
"""Test whether a catalog codebook lies on an affine checksum hyperplane."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))
SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
  sys.path.insert(0, str(SCRIPTS))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from certify_checksum_quadratic_no_go import modular_rank


def word_bits(word: int, width: int) -> tuple[int, ...]:
  return tuple((int(word) >> bit) & 1 for bit in range(width))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument(
    "--checksum-primes", type=int, nargs="+",
    default=(2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31),
  )
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  entry = load_modular_cache(args.cache)[
    (args.modulus, args.target, False)
  ]
  if entry[7]:
    raise ValueError("analysis currently requires a zero-auxiliary leaf")
  left_width, right_width = map(int, entry[:2])
  rows = [
    word_bits(left_word, left_width) + word_bits(right_word, right_width)
    for left_word, right_word, auxiliary_word in entry[5]
    if not auxiliary_word
  ]
  differences = np.asarray([
    [value - reference for value, reference in zip(row, rows[0])]
    for row in rows[1:]
  ], dtype=np.int64)
  records = []
  for prime in args.checksum_primes:
    rank, _pivots = modular_rank(differences, prime)
    records.append({
      "checksum_prime": prime,
      "difference_rank": rank,
      "coefficient_nullity": left_width + right_width - rank,
      "nonconstant_affine_checksum_possible": rank < left_width + right_width,
    })
  result = {
    "format": "cryptoqubo.catalog-affine-checksum-analysis.v1",
    "modulus": args.modulus,
    "target": args.target,
    "left_basis": list(entry[2]),
    "right_basis": list(entry[3]),
    "zero_witnesses": len(rows),
    "original_variables": left_width + right_width,
    "records": records,
    "conclusion": (
      "Full difference rank for every tested field: the catalog codebook "
      "does not lie on a nonconstant affine checksum hyperplane."
      if all(not record["nonconstant_affine_checksum_possible"]
             for record in records)
      else
      "At least one tested field admits nonconstant affine checksums."
    ),
  }
  rendered = json.dumps(result, indent=2)
  print(rendered)
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered + "\n", encoding="utf-8")


if __name__ == "__main__":
  main()
