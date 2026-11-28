#!/usr/bin/env python3
"""Audit exact coordinate symmetries of complete fixed-product leaves.

This script deliberately analyzes only complete catalog certificates.  A
partial semantic core can have a small and highly non-unique coefficient
vertex, so comparing such vertices across primes is not evidence for a
parametric leaf generator.

For a Boolean QUBO

    E(x) = c + sum_i l_i x_i + sum_{i<j} q_ij x_i x_j,

global bit complement is an exact symmetry iff

    2 l_i + sum_{j != i} q_ij = 0

for every coordinate.  Equivalently, the corresponding Ising model has zero
field.  The audit also checks operand-swap symmetry and reports whether the
stored vertex is invariant under permutations of equal-weight radix digits.
The last check describes the stored certificate only; failure does not rule
out a different certificate with that symmetry.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
from typing import Sequence

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache


def split_zero_auxiliary_qubo(
    coefficients: Sequence[int], variable_count: int
) -> tuple[tuple[int, ...], dict[tuple[int, int], int], int]:
  """Return linear terms, pair terms, and the constant."""
  expected = variable_count * (variable_count + 1) // 2 + 1
  if len(coefficients) != expected:
    raise ValueError(
      f"expected {expected} coefficients for {variable_count} variables"
    )
  linear = tuple(map(int, coefficients[:variable_count]))
  position = variable_count
  pairs = {}
  for first in range(variable_count):
    for second in range(first + 1, variable_count):
      pairs[first, second] = int(coefficients[position])
      position += 1
  return linear, pairs, int(coefficients[-1])


def pair_value(
    pairs: dict[tuple[int, int], int], first: int, second: int
) -> int:
  if first == second:
    raise ValueError("a QUBO pair needs two distinct coordinates")
  return pairs[min(first, second), max(first, second)]


def permutation_residual(
    linear: Sequence[int],
    pairs: dict[tuple[int, int], int],
    permutation: Sequence[int],
) -> int:
  """Maximum coefficient residual under one coordinate permutation."""
  permutation = tuple(map(int, permutation))
  if set(permutation) != set(range(len(linear))):
    raise ValueError("not a coordinate permutation")
  residuals = [
    abs(int(linear[index]) - int(linear[permutation[index]]))
    for index in range(len(linear))
  ]
  residuals.extend(
    abs(
      pair_value(pairs, first, second)
      - pair_value(pairs, permutation[first], permutation[second])
    )
    for first in range(len(linear))
    for second in range(first + 1, len(linear))
  )
  return max(residuals, default=0)


def equal_weight_residual(
    linear: Sequence[int],
    pairs: dict[tuple[int, int], int],
    left_basis: Sequence[int],
    right_basis: Sequence[int],
) -> int:
  """Maximum residual under adjacent swaps of equal-weight digits."""
  width = len(left_basis)
  residual = 0
  for offset, basis in ((0, left_basis), (width, right_basis)):
    by_weight: dict[int, list[int]] = {}
    for index, weight in enumerate(basis):
      by_weight.setdefault(int(weight), []).append(offset + index)
    for indices in by_weight.values():
      for first, second in zip(indices, indices[1:]):
        permutation = list(range(len(linear)))
        permutation[first], permutation[second] = second, first
        residual = max(
          residual,
          permutation_residual(linear, pairs, permutation),
        )
  return residual


def audit(cache_path: Path, minimum_modulus: int = 0) -> dict:
  entries = load_modular_cache(cache_path)
  records = []
  for (modulus, target, square), entry in sorted(entries.items()):
    if square or target != 1 or modulus < minimum_modulus or entry[7]:
      continue
    left_width, right_width = int(entry[0]), int(entry[1])
    if left_width + right_width <= 0:
      continue
    left_basis, right_basis = tuple(entry[2]), tuple(entry[3])
    variable_count = left_width + right_width
    linear, pairs, _constant = split_zero_auxiliary_qubo(
      entry[6], variable_count
    )
    fields_x4 = tuple(
      2 * linear[index] + sum(
        pair_value(pairs, index, other)
        for other in range(variable_count) if other != index
      )
      for index in range(variable_count)
    )
    swap_residual = None
    if left_width == right_width:
      permutation = tuple(
        list(range(left_width, variable_count))
        + list(range(left_width))
      )
      swap_residual = permutation_residual(linear, pairs, permutation)
    repeated_residual = equal_weight_residual(
      linear, pairs, left_basis, right_basis
    )
    records.append({
      "modulus": modulus,
      "widths": [left_width, right_width],
      "left_basis": list(left_basis),
      "right_basis": list(right_basis),
      "basis_sums_are_zero_mod_p": (
        sum(left_basis) % modulus == 0
        and sum(right_basis) % modulus == 0
      ),
      "global_complement_invariant": not any(fields_x4),
      "maximum_zero_field_residual_x4": max(
        map(abs, fields_x4), default=0
      ),
      "operand_swap_invariant": swap_residual == 0,
      "maximum_operand_swap_residual": swap_residual,
      "equal_weight_permutation_invariant": repeated_residual == 0,
      "maximum_equal_weight_permutation_residual": repeated_residual,
      "maximum_absolute_coefficient": max(
        (abs(int(value)) for value in entry[6]), default=0
      ),
    })
  return {
    "cache": str(cache_path),
    "scope": "complete zero-auxiliary target-one catalog leaves",
    "records": records,
    "all_complement_invariant": bool(records) and all(
      record["global_complement_invariant"] for record in records
    ),
    "all_odd_moduli_complement_invariant": bool(
      [record for record in records if record["modulus"] % 2]
    ) and all(
      record["global_complement_invariant"]
      for record in records if record["modulus"] % 2
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--minimum-modulus", type=int, default=0)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  result = audit(args.cache, args.minimum_modulus)
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
