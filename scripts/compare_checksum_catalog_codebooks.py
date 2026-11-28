#!/usr/bin/env python3
"""Compare an affine-checksum codebook with a verified catalog leaf.

The comparison is deliberately fiber-wise.  A checksum may cover every
semantic residue pair while choosing representatives whose collective
quadratic moments cannot be separated.  A catalog leaf for the same radix
provides a successful control codebook and therefore exposes exactly which
representative choices the checksum rule got wrong.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  qubo_energy,
)
from scripts.analyze_quadratic_zero_rank import (
  gf2_row_rank,
  quadratic_feature_bits,
)


def word_bits(word: int, width: int) -> tuple[int, ...]:
  return tuple((int(word) >> bit) & 1 for bit in range(width))


def gf2_rank(rows: list[tuple[int, ...]]) -> tuple[int, int]:
  variables = len(rows[0])
  features = 1 + variables + variables * (variables - 1) // 2
  rank, _basis, _sources = gf2_row_rank(
    (quadratic_feature_bits(row) for row in rows), features
  )
  return rank, features - rank


def checksum_value(row: tuple[int, ...], checksum: dict) -> int:
  return sum(
    int(coefficient) * bit
    for coefficient, bit in zip(checksum["coefficients"], row)
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("checksum", type=Path)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  checksum_payload = json.loads(args.checksum.read_text(encoding="utf-8"))
  modulus = int(checksum_payload["modulus"])
  target = int(checksum_payload["target"])
  cache = load_modular_cache(args.cache)
  entry = cache[(modulus, target, False)]
  left_width, right_width = map(int, entry[:2])
  if entry[7]:
    raise ValueError("comparison currently requires a zero-aux catalog leaf")
  problem = ExistentialModularMultiplicationProblem(
    modulus, target, entry[2], entry[3]
  )
  groups = problem.semantic_groups()

  catalog = {}
  for left_word, right_word, auxiliary_word in entry[5]:
    if auxiliary_word:
      raise ValueError("catalog zero minterm has unexpected auxiliaries")
    row = word_bits(left_word, left_width) + word_bits(
      right_word, right_width
    )
    semantic = problem.residues(row)
    if semantic in catalog and catalog[semantic] != row:
      raise ValueError(f"duplicate catalog representative for {semantic}")
    catalog[semantic] = row
  checksum_rows = {
    tuple(map(int, witness["semantic"])):
      tuple(map(int, witness["original"]))
    for witness in checksum_payload["zero_witnesses"]
  }
  if set(catalog) != set(groups) or set(checksum_rows) != set(groups):
    raise ValueError("catalog/checksum semantics do not match the problem")

  checksum = checksum_payload["checksum"]
  checksum_modulus = int(checksum["prime"])
  checksum_constant = int(checksum.get("constant", 0))
  coefficients = entry[6]
  details = []
  same = 0
  catalog_satisfies_checksum = 0
  checksum_is_catalog_zero = 0
  catalog_zero_counts = []
  catalog_zero_checksum_counts = []
  for semantic in sorted(groups):
    catalog_row = catalog[semantic]
    checksum_row = checksum_rows[semantic]
    choices = groups[semantic]
    zero_choices = [
      tuple(row) for row in choices
      if qubo_energy(coefficients, row) == 0
    ]
    zero_checksum_choices = [
      row for row in zero_choices
      if (checksum_value(row, checksum) - checksum_constant)
         % checksum_modulus == 0
    ]
    catalog_checksum_residue = (
      checksum_value(catalog_row, checksum) - checksum_constant
    ) % checksum_modulus
    checksum_energy = qubo_energy(coefficients, checksum_row)
    equal = catalog_row == checksum_row
    same += int(equal)
    catalog_satisfies_checksum += int(catalog_checksum_residue == 0)
    checksum_is_catalog_zero += int(checksum_energy == 0)
    catalog_zero_counts.append(len(zero_choices))
    catalog_zero_checksum_counts.append(len(zero_checksum_choices))
    if not equal or checksum_energy != 0 or catalog_checksum_residue:
      details.append({
        "semantic": list(semantic),
        "catalog_original": list(catalog_row),
        "checksum_original": list(checksum_row),
        "hamming_distance": sum(
          left != right for left, right in zip(catalog_row, checksum_row)
        ),
        "catalog_checksum_residue": catalog_checksum_residue,
        "checksum_row_catalog_energy": checksum_energy,
        "fiber_representations": len(choices),
        "catalog_zero_representations": len(zero_choices),
        "catalog_zero_checksum_representations": len(zero_checksum_choices),
      })

  catalog_ordered = [catalog[semantic] for semantic in sorted(groups)]
  checksum_ordered = [checksum_rows[semantic] for semantic in sorted(groups)]
  catalog_rank, catalog_nullity = gf2_rank(catalog_ordered)
  checksum_rank, checksum_nullity = gf2_rank(checksum_ordered)
  result = {
    "format": "cryptoqubo.checksum-catalog-codebook-comparison.v1",
    "modulus": modulus,
    "target": target,
    "left_basis": list(entry[2]),
    "right_basis": list(entry[3]),
    "semantic_fibers": len(groups),
    "original_variables": problem.n,
    "checksum_prime": checksum_modulus,
    "same_representative_fibers": same,
    "different_representative_fibers": len(groups) - same,
    "catalog_representatives_satisfying_checksum": catalog_satisfies_checksum,
    "checksum_representatives_zero_under_catalog_qubo": (
      checksum_is_catalog_zero
    ),
    "fibers_with_a_catalog_zero_satisfying_checksum": sum(
      count > 0 for count in catalog_zero_checksum_counts
    ),
    "catalog_zero_representations_per_fiber": {
      "minimum": min(catalog_zero_counts),
      "maximum": max(catalog_zero_counts),
      "total": sum(catalog_zero_counts),
    },
    "catalog_zero_checksum_representations_per_fiber": {
      "minimum": min(catalog_zero_checksum_counts),
      "maximum": max(catalog_zero_checksum_counts),
      "total": sum(catalog_zero_checksum_counts),
    },
    "quadratic_feature_gf2": {
      "catalog": {"rank": catalog_rank, "nullity": catalog_nullity},
      "checksum": {"rank": checksum_rank, "nullity": checksum_nullity},
    },
    "differing_fibers": details,
  }
  rendered = json.dumps(result, indent=2)
  print(rendered)
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered + "\n", encoding="utf-8")


if __name__ == "__main__":
  main()
