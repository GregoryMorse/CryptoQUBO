#!/usr/bin/env python3
"""Certify when a checksum codebook has no separating QUBO.

The checksum can be encoded exactly by appending the binary integer quotient
``t`` in ``c + a.x = q*t``.  This guarantees a family of quadratic zero
relations: the checksum equation times every affine monomial.  If the selected
valid witnesses have no other quadratic relations, every quadratic that is
zero on them is also zero on *every* checksum-satisfying row.  One invalid row
on that checksum slice then proves that no positive-gap QUBO exists, even with
the quotient bits present.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from analyze_quadratic_zero_rank import checksum_quotient_rows, load_zero_rows


def feature_matrix(rows):
  bits = np.asarray(rows, dtype=np.int64)
  columns = [bits]
  pair_columns = [
    bits[:, left] * bits[:, right]
    for left in range(bits.shape[1])
    for right in range(left + 1, bits.shape[1])
  ]
  if pair_columns:
    columns.append(np.column_stack(pair_columns))
  columns.append(np.ones((len(rows), 1), dtype=np.int64))
  return np.column_stack(columns)


def modular_rank(matrix, prime: int, source_indices=None):
  """Dense row echelon rank over a small odd prime."""
  values = np.asarray(matrix, dtype=np.int64).copy() % prime
  row_count, column_count = values.shape
  if source_indices is None:
    sources = np.arange(row_count, dtype=np.int64)
  else:
    sources = np.asarray(source_indices, dtype=np.int64).copy()
  rank = 0
  pivots = []
  for column in range(column_count):
    candidates = np.flatnonzero(values[rank:, column])
    if not len(candidates):
      continue
    pivot = rank + int(candidates[0])
    if pivot != rank:
      values[[rank, pivot]] = values[[pivot, rank]]
      sources[[rank, pivot]] = sources[[pivot, rank]]
    inverse = pow(int(values[rank, column]), -1, prime)
    values[rank, column:] = values[rank, column:] * inverse % prime
    below = np.flatnonzero(values[rank + 1:, column]) + rank + 1
    if len(below):
      factors = values[below, column].copy()
      values[below, column:] = (
        values[below, column:]
        - factors[:, None] * values[rank, column:][None, :]
      ) % prime
    pivots.append((int(sources[rank]), column))
    rank += 1
    if rank == row_count:
      break
  return rank, pivots


def checksum_linear_coefficients(payload, quotient_width: int):
  checksum = payload["checksum"]
  original_count = int(payload["original_bits"])
  linear = list(map(int, checksum["coefficients"]))
  if len(linear) != original_count:
    raise ValueError("checksum coefficient count mismatch")
  modulus = int(checksum["prime"])
  linear.extend(-modulus * (1 << bit) for bit in range(quotient_width))
  return -int(checksum.get("constant", 0)), tuple(linear)


def checksum_ideal_generators(constant: int, linear):
  """Coefficient rows for L and L*x_j in QUBO feature order."""
  variable_count = len(linear)
  pair_offset = variable_count
  constant_column = 1 + variable_count + variable_count * (variable_count - 1) // 2 - 1

  def pair_column(left, right):
    if left > right:
      left, right = right, left
    before = left * (2 * variable_count - left - 1) // 2
    return pair_offset + before + (right - left - 1)

  generators = []
  base = np.zeros(constant_column + 1, dtype=np.int64)
  base[:variable_count] = linear
  base[constant_column] = constant
  generators.append(base)
  for variable in range(variable_count):
    row = np.zeros_like(base)
    row[variable] += constant + linear[variable]
    for other, coefficient in enumerate(linear):
      if other != variable:
        row[pair_column(variable, other)] += coefficient
    generators.append(row)
  return np.asarray(generators)


def semantic_value(bits, basis, modulus):
  return sum(int(bit) * weight for bit, weight in zip(bits, basis)) % modulus


def find_invalid_checksum_row(payload, quotient_width: int, seed: int, trials: int):
  rng = np.random.default_rng(seed)
  original_count = int(payload["original_bits"])
  left_basis = tuple(map(int, payload["left_basis"]))
  right_basis = tuple(map(int, payload["right_basis"]))
  left_width = len(left_basis)
  checksum = payload["checksum"]
  coefficients = np.asarray(checksum["coefficients"], dtype=np.int64)
  constant = int(checksum.get("constant", 0))
  q = int(checksum["prime"])
  target = int(payload["target"])
  modulus = int(payload["modulus"])
  for _ in range(trials):
    original = rng.integers(0, 2, size=original_count, dtype=np.int8)
    total = int(coefficients @ original) - constant
    quotient, remainder = divmod(total, q)
    if remainder or quotient >= (1 << quotient_width):
      continue
    left = semantic_value(original[:left_width], left_basis, modulus)
    right = semantic_value(original[left_width:], right_basis, modulus)
    if left * right % modulus == target:
      continue
    quotient_bits = tuple((quotient >> bit) & 1 for bit in range(quotient_width))
    return {
      "original": original.astype(int).tolist(),
      "checksum_quotient": quotient,
      "checksum_quotient_bits": list(quotient_bits),
      "semantic": [left, right],
      "product_residue": left * right % modulus,
    }
  return None


def sample_checksum_slice_rows(payload, quotient_width: int, seed: int, count: int):
  """Sample arbitrary (usually invalid) rows on the encoded checksum slice."""
  rng = np.random.default_rng(seed)
  original_count = int(payload["original_bits"])
  checksum = payload["checksum"]
  coefficients = np.asarray(checksum["coefficients"], dtype=np.int64)
  constant = int(checksum.get("constant", 0))
  q = int(checksum["prime"])
  rows = []
  draws = 0
  batch_size = max(4096, min(65536, count * q * 2))
  while len(rows) < count:
    batch = rng.integers(0, 2, size=(batch_size, original_count), dtype=np.int8)
    totals = batch.astype(np.int64) @ coefficients - constant
    accepted = np.flatnonzero(totals % q == 0)
    for index in accepted:
      quotient = int(totals[index] // q)
      if 0 <= quotient < (1 << quotient_width):
        quotient_bits = tuple(
          (quotient >> bit) & 1 for bit in range(quotient_width)
        )
        rows.append(tuple(map(int, batch[index])) + quotient_bits)
        if len(rows) == count:
          break
    draws += batch_size
  return rows, draws


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificate", type=Path)
  parser.add_argument("--field-prime", type=int, default=65521)
  parser.add_argument("--sample-size", type=int, default=1000)
  parser.add_argument("--seed", type=int, default=409317)
  parser.add_argument("--invalid-trials", type=int, default=100000)
  parser.add_argument("--slice-samples", type=int, default=4092)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  payload, original_rows, _semantics = load_zero_rows(args.certificate)
  rows, augmentation = checksum_quotient_rows(payload, original_rows)
  quotient_width = int(augmentation["checksum_quotient_width"])
  features = feature_matrix(rows)
  feature_count = features.shape[1]

  constant, linear = checksum_linear_coefficients(payload, quotient_width)
  ideal = checksum_ideal_generators(constant, linear)
  ideal_rank, _ideal_pivots = modular_rank(ideal, args.field_prime)
  rank_upper_bound = feature_count - ideal_rank

  rng = np.random.default_rng(args.seed)
  sample_size = min(len(rows), max(args.sample_size, rank_upper_bound))
  sample_indices = rng.choice(len(rows), size=sample_size, replace=False)
  sample_rank, pivots = modular_rank(
    features[sample_indices],
    args.field_prime,
    source_indices=sample_indices,
  )
  invalid = find_invalid_checksum_row(
    payload, quotient_width, args.seed + 1, args.invalid_trials
  )
  slice_rows, slice_draws = sample_checksum_slice_rows(
    payload, quotient_width, args.seed + 2, args.slice_samples
  )
  slice_rank, slice_pivots = modular_rank(
    feature_matrix(slice_rows), args.field_prime
  )
  union_rank, _union_pivots = modular_rank(
    np.vstack((features, feature_matrix(slice_rows))), args.field_prime
  )
  selected_spans_slice = sample_rank == union_rank
  exact_span = sample_rank == rank_upper_bound
  no_go = exact_span and invalid is not None
  result = {
    "format": "checksum-quadratic-no-go-v1",
    "source": str(args.certificate),
    "modulus": payload.get("modulus"),
    "target": payload.get("target"),
    "original_variables": int(payload["original_bits"]),
    "checksum_quotient_variables": quotient_width,
    "total_variables": len(rows[0]),
    "quadratic_feature_count": feature_count,
    "field_prime": args.field_prime,
    "checksum_ideal_generator_count": len(ideal),
    "checksum_ideal_rank": ideal_rank,
    "selected_zero_rank_upper_bound": rank_upper_bound,
    "sample_size": sample_size,
    "selected_zero_sample_rank": sample_rank,
    "exact_quadratic_nullspace_is_checksum_ideal": exact_span,
    "rank_witness_source_indices": [source for source, _column in pivots],
    "invalid_checksum_satisfying_witness": invalid,
    "checksum_slice_sample_count": len(slice_rows),
    "checksum_slice_random_draws": slice_draws,
    "checksum_slice_sample_rank": slice_rank,
    "selected_plus_checksum_slice_rank": union_rank,
    "checksum_slice_rank_witness_rows": [source for source, _column in slice_pivots],
    "selected_valid_rows_span_sampled_checksum_slice_mod_field": selected_spans_slice,
    "no_positive_gap_qubo": no_go,
  }
  if no_go:
    result["conclusion"] = (
      "The selected valid witnesses span the same degree-2 feature space as "
      "the sampled checksum slice. Every QUBO zero on those witnesses "
      "therefore vanishes on the supplied invalid checksum-satisfying row, "
      "so a positive-gap separator is impossible for this augmented "
      "codebook."
    )
  else:
    result["conclusion"] = (
      "The requested rank equality or invalid checksum witness was not "
      "established; this run is not a no-go certificate."
    )
  rendered = json.dumps(result, indent=2)
  print(rendered)
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered + "\n", encoding="utf-8")


if __name__ == "__main__":
  main()
