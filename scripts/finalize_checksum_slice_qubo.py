#!/usr/bin/env python3
"""Turn a positive exact checksum-slice codebook into a verified QUBO.

The script refits a sparse rational separator on every checksum-satisfying
row, reconstructs it exactly, then adds the smallest integer multiple of the
square of the checksum equation needed to dominate every off-slice row.  The
final certificate is exhaustively checked over the entire lifted Boolean
cube and emitted in CryptoQUBO's original/auxiliary coefficient ordering.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  verify_existential_modular_multiplication_qubo,
)
from scripts.analyze_quadratic_zero_rank import (
  checksum_quotient_rows,
  load_zero_rows,
)
from scripts.certify_checksum_quadratic_no_go import (
  checksum_linear_coefficients,
  feature_matrix,
  semantic_value,
)


def flat_pair_index(count: int, left: int, right: int) -> int:
  if left > right:
    left, right = right, left
  before = left * (2 * count - left - 1) // 2
  return count + before + right - left - 1


def checksum_square_coefficients(
    constant: int, linear: tuple[int, ...]
) -> list[int]:
  count = len(linear)
  result = [0] * (1 + count + count * (count - 1) // 2)
  for index, value in enumerate(linear):
    result[index] = value * value + 2 * constant * value
  for left in range(count):
    for right in range(left + 1, count):
      result[flat_pair_index(count, left, right)] = (
        2 * linear[left] * linear[right]
      )
  result[-1] = constant * constant
  return result


def flat_to_cryptoqubo(
    flat: list[int], original_count: int, auxiliary_count: int
) -> list[int]:
  total = original_count + auxiliary_count
  result = list(flat[:original_count])
  result.extend(
    flat[flat_pair_index(total, left, right)]
    for left in range(original_count)
    for right in range(left + 1, original_count)
  )
  result.extend(
    flat[flat_pair_index(total, original, original_count + auxiliary)]
    for auxiliary in range(auxiliary_count)
    for original in range(original_count)
  )
  result.extend(flat[original_count:total])
  result.extend(
    flat[flat_pair_index(
      total, original_count + left, original_count + right
    )]
    for left in range(auxiliary_count)
    for right in range(left + 1, auxiliary_count)
  )
  result.append(flat[-1])
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("artifact", type=Path)
  parser.add_argument("--coefficient-bound", type=float, default=1000.0)
  parser.add_argument("--maximum-denominator", type=int, default=1_000_000)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  payload, original_zero_rows, semantics = load_zero_rows(args.artifact)
  zero_rows, augmentation = checksum_quotient_rows(
    payload, original_zero_rows
  )
  quotient_width = int(augmentation["checksum_quotient_width"])
  original_count = int(payload["original_bits"])
  total = original_count + quotient_width
  checksum_constant, checksum_linear = checksum_linear_coefficients(
    payload, quotient_width
  )

  modulus = int(payload["modulus"])
  target = int(payload["target"])
  left_basis = tuple(map(int, payload["left_basis"]))
  right_basis = tuple(map(int, payload["right_basis"]))
  left_width = len(left_basis)
  slice_rows = []
  slice_valid = []
  all_rows = []
  all_valid = []
  all_checksum_values = []
  for row in itertools.product((0, 1), repeat=total):
    original = row[:original_count]
    left = semantic_value(original[:left_width], left_basis, modulus)
    right = semantic_value(original[left_width:], right_basis, modulus)
    valid = left * right % modulus == target
    checksum_value = checksum_constant + sum(
      coefficient * bit
      for coefficient, bit in zip(checksum_linear, row)
    )
    all_rows.append(row)
    all_valid.append(valid)
    all_checksum_values.append(checksum_value)
    if checksum_value == 0:
      slice_rows.append(row)
      slice_valid.append(valid)

  zero_features = feature_matrix(zero_rows).astype(float)
  slice_features = feature_matrix(slice_rows).astype(float)
  feature_count = slice_features.shape[1]
  # Sparse L1 refit. Variables are (coefficient, absolute-value envelope).
  objective = np.r_[np.zeros(feature_count), np.ones(feature_count)]
  lower_bounds = np.where(np.asarray(slice_valid), 0.0, 1.0)
  inequalities = [
    np.column_stack((-slice_features, np.zeros_like(slice_features))),
    np.column_stack((np.eye(feature_count), -np.eye(feature_count))),
    np.column_stack((-np.eye(feature_count), -np.eye(feature_count))),
  ]
  right_hand = np.r_[
    -lower_bounds,
    np.zeros(2 * feature_count),
  ]
  lp = linprog(
    objective,
    A_ub=np.vstack(inequalities),
    b_ub=right_hand,
    A_eq=np.column_stack((zero_features, np.zeros_like(zero_features))),
    b_eq=np.zeros(len(zero_features)),
    bounds=(
      [(-args.coefficient_bound, args.coefficient_bound)] * feature_count
      + [(0.0, args.coefficient_bound)] * feature_count
    ),
    method="highs",
    options={
      "dual_feasibility_tolerance": 1e-9,
      "primal_feasibility_tolerance": 1e-9,
    },
  )
  if not lp.success:
    raise RuntimeError(f"slice coefficient refit failed: {lp.message}")

  rational = [
    Fraction(float(value)).limit_denominator(args.maximum_denominator)
    for value in lp.x[:feature_count]
  ]
  denominator = math.lcm(*(value.denominator for value in rational))
  integer_slice = [int(value * denominator) for value in rational]
  integer_margin = denominator
  zero_exact = [
    sum(coefficient * feature for coefficient, feature in zip(
      integer_slice, row
    ))
    for row in feature_matrix(zero_rows).tolist()
  ]
  slice_energies = [
    sum(coefficient * feature for coefficient, feature in zip(
      integer_slice, row
    ))
    for row in feature_matrix(slice_rows).tolist()
  ]
  if any(zero_exact):
    raise RuntimeError("rational reconstruction lost an exact selected zero")
  if any(
      energy < (0 if valid else integer_margin)
      for energy, valid in zip(slice_energies, slice_valid)
  ):
    raise RuntimeError("rational reconstruction lost the slice margin")

  penalty = checksum_square_coefficients(
    checksum_constant, checksum_linear
  )
  all_features = feature_matrix(all_rows).tolist()
  residual_energies = [
    sum(coefficient * feature for coefficient, feature in zip(
      integer_slice, row
    ))
    for row in all_features
  ]
  penalty_multiplier = 0
  for residual, checksum_value, valid in zip(
      residual_energies, all_checksum_values, all_valid
  ):
    if checksum_value == 0:
      continue
    required = 0 if valid else integer_margin
    if residual < required:
      penalty_multiplier = max(
        penalty_multiplier,
        (required - residual + checksum_value * checksum_value - 1)
        // (checksum_value * checksum_value),
      )
  final_flat = [
    residual + penalty_multiplier * checksum_term
    for residual, checksum_term in zip(integer_slice, penalty)
  ]
  cryptoqubo_coefficients = flat_to_cryptoqubo(
    final_flat, original_count, quotient_width
  )
  problem = ExistentialModularMultiplicationProblem(
    modulus, target, left_basis, right_basis
  )
  verified, message, witnesses = verify_existential_modular_multiplication_qubo(
    problem,
    cryptoqubo_coefficients,
    quotient_width,
    tolerance=0.0,
  )
  if not verified:
    raise RuntimeError(f"final exhaustive verification failed: {message}")

  result = {
    "format": "cryptoqubo.verified-checksum-qubo.v1",
    "status": "verified",
    "source": str(args.artifact),
    "modulus": modulus,
    "target": target,
    "left_basis": list(left_basis),
    "right_basis": list(right_basis),
    "original_variables": original_count,
    "auxiliary_variables": quotient_width,
    "checksum": payload["checksum"],
    "checksum_quotient": augmentation,
    "slice_rows": len(slice_rows),
    "slice_invalid_rows": sum(not value for value in slice_valid),
    "rational_common_denominator": denominator,
    "integer_invalid_margin": integer_margin,
    "checksum_penalty_multiplier": penalty_multiplier,
    "coefficients": cryptoqubo_coefficients,
    "maximum_absolute_coefficient": max(map(abs, cryptoqubo_coefficients)),
    "nonzero_coefficients": sum(value != 0 for value in cryptoqubo_coefficients),
    "semantic_witnesses": len(witnesses),
    "verification": message,
    "zero_witnesses": [
      {
        "semantic": list(semantic),
        "original": list(original),
        "auxiliary": list(auxiliary),
      }
      for semantic, original, auxiliary in witnesses
    ],
  }
  rendered = json.dumps(result, indent=2)
  print(json.dumps({
    key: value for key, value in result.items()
    if key not in ("coefficients", "zero_witnesses")
  }, indent=2))
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(rendered + "\n", encoding="utf-8")


if __name__ == "__main__":
  main()
