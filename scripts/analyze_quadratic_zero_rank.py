#!/usr/bin/env python3
"""Certify how much quadratic freedom remains after fixing zero witnesses.

For ``n`` binary variables, a QUBO (including its constant) has
``1 + n + n(n-1)/2`` coefficients.  Every selected zero witness imposes one
homogeneous equation on those coefficients.  If the corresponding feature
rows have full rank, the only quadratic that vanishes on all selected rows is
the zero polynomial, so no positive-gap QUBO can expose that codebook.

The primary certificate is rank over GF(2).  Full rank modulo 2 proves full
rank over the rationals/reals because it exhibits a square minor with odd
determinant.  The computation uses Python integer bitsets and therefore stays
small even when the input contains thousands of witnesses.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Iterable, Sequence


def quadratic_feature_bits(row: Sequence[int]) -> int:
  """Return ``(x_i, x_i*x_j, 1)`` as one GF(2) bitset."""
  bits = tuple(int(value) for value in row)
  if any(value not in (0, 1) for value in bits):
    raise ValueError("quadratic feature rows require binary inputs")
  feature = 0
  column = 0
  for value in bits:
    feature |= value << column
    column += 1
  for left in range(len(bits)):
    for right in range(left + 1, len(bits)):
      feature |= (bits[left] & bits[right]) << column
      column += 1
  feature |= 1 << column
  return feature


def gf2_row_rank(rows: Iterable[int], column_count: int):
  """Return rank, pivot basis, and source indices over GF(2)."""
  basis: dict[int, int] = {}
  sources: dict[int, int] = {}
  for source_index, original in enumerate(rows):
    value = int(original)
    while value:
      pivot = value.bit_length() - 1
      previous = basis.get(pivot)
      if previous is None:
        basis[pivot] = value
        sources[pivot] = source_index
        break
      value ^= previous
    if len(basis) == column_count:
      break
  return len(basis), basis, sources


def load_zero_rows(path: Path):
  payload = json.loads(path.read_text(encoding="utf-8"))
  witnesses = payload.get("zero_witnesses")
  if not witnesses:
    raise ValueError(f"{path} has no zero_witnesses")
  rows = []
  semantics = []
  for witness in witnesses:
    original = tuple(map(int, witness["original"]))
    auxiliary = tuple(map(int, witness.get("auxiliary", ())))
    rows.append(original + auxiliary)
    semantics.append(witness.get("semantic"))
  width = len(rows[0])
  if any(len(row) != width for row in rows):
    raise ValueError("zero witnesses have inconsistent widths")
  return payload, rows, semantics


def checksum_quotient_rows(payload, rows):
  """Append a unique binary quotient for an encoded affine checksum."""
  checksum = payload.get("checksum")
  if not checksum:
    raise ValueError("certificate has no checksum metadata")
  modulus = int(checksum["prime"])
  constant = int(checksum.get("constant", 0))
  coefficients = tuple(map(int, checksum["coefficients"]))
  original_count = int(payload.get("original_bits", len(coefficients)))
  if len(coefficients) != original_count:
    raise ValueError("checksum coefficient count does not match original bits")
  quotients = []
  for row in rows:
    total = sum(
      coefficient * bit
      for coefficient, bit in zip(coefficients, row[:original_count])
    ) - constant
    quotient, remainder = divmod(total, modulus)
    if remainder:
      raise ValueError("selected witness does not satisfy the checksum")
    if quotient < 0:
      raise ValueError("negative checksum quotient is not supported")
    quotients.append(quotient)
  quotient_width = max(1, max(quotients).bit_length())
  augmented = [
    row + tuple((quotient >> bit) & 1 for bit in range(quotient_width))
    for row, quotient in zip(rows, quotients)
  ]
  return augmented, {
    "checksum_quotient_encoded": True,
    "checksum_quotient_width": quotient_width,
    "checksum_quotient_min": min(quotients),
    "checksum_quotient_max": max(quotients),
    "checksum_exact_linear_relation": (
      "sum(coefficients[i] * x[i]) - constant "
      "- checksum_prime * binary_value(quotient_bits) = 0"
    ),
  }


def analyze(path: Path, *, augment_checksum_quotient: bool = False):
  payload, rows, semantics = load_zero_rows(path)
  augmentation = {"checksum_quotient_encoded": False}
  if augment_checksum_quotient:
    rows, augmentation = checksum_quotient_rows(payload, rows)
  variable_count = len(rows[0])
  feature_count = 1 + variable_count + variable_count * (variable_count - 1) // 2
  feature_rows = (quadratic_feature_bits(row) for row in rows)
  rank, basis, sources = gf2_row_rank(feature_rows, feature_count)
  independent_indices = [sources[pivot] for pivot in sorted(sources)]
  result = {
    "format": "quadratic-zero-feature-rank-v1",
    "source": str(path),
    "modulus": payload.get("modulus"),
    "target": payload.get("target"),
    "zero_witness_count": len(rows),
    "variable_count": variable_count,
    "quadratic_feature_count": feature_count,
    "rank_field": "GF(2)",
    "rank": rank,
    "nullity_upper_bound_over_reals": feature_count - rank,
    "full_rank": rank == feature_count,
    "independent_source_indices": independent_indices,
    "independent_semantics": [semantics[index] for index in independent_indices],
    **augmentation,
  }
  if rank == feature_count:
    result["conclusion"] = (
      "The selected zero rows contain a full-rank quadratic-feature minor "
      "modulo 2. Therefore their feature matrix has full column rank over "
      "the rationals and reals; only the zero quadratic vanishes on every "
      "selected witness, so no positive-gap QUBO exposes this codebook."
    )
  else:
    result["conclusion"] = (
      "GF(2) did not certify full real rank. The reported nullity is only an "
      "upper bound on real nullity; an odd-prime or rational rank test is "
      "required before attempting separation."
    )
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificate", type=Path)
  parser.add_argument("--output", type=Path)
  parser.add_argument(
    "--augment-checksum-quotient",
    action="store_true",
    help="append binary bits for the exact integer checksum quotient",
  )
  args = parser.parse_args()

  result = analyze(
    args.certificate,
    augment_checksum_quotient=args.augment_checksum_quotient,
  )
  rendered = json.dumps(result, indent=2)
  print(rendered)
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered + "\n", encoding="utf-8")


if __name__ == "__main__":
  main()
