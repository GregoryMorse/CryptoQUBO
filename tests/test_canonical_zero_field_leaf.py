import numpy as np

from scripts.canonicalize_zero_field_leaf import (
  decode_fixed_product_minterms,
  complement_paired_residue_code,
  complement_rule_zero_rows,
  pair_indices,
  spin_features,
  toeplitz_low_rank_diagnostic,
)


def test_legacy_fixed_product_minterms_decode_little_endian_words():
  assert decode_fixed_product_minterms(((1, 2, 0),), 2, 2) == (
    (1, 0, 0, 1),
  )


def test_complement_paired_greedy_rule_has_exact_residues():
  basis = (1, 1, 2, 3)
  code = complement_paired_residue_code(7, basis, "complement_greedy")
  for residue, bits in code.items():
    assert sum(bit * weight for bit, weight in zip(bits, basis)) % 7 == residue
    assert code[-residue % 7] == tuple(1 - bit for bit in bits)
  rows = complement_rule_zero_rows(
    7, basis, basis, "complement_greedy"
  )
  assert len(rows) == 6


def test_spin_feature_order_matches_pair_order():
  bits = (0, 1, 1)
  spins = (-1, 1, 1)
  assert spin_features(bits) == tuple(
    spins[first] * spins[second] for first, second in pair_indices(3)
  )


def test_exact_block_toeplitz_matrix_has_zero_residual():
  matrix = np.zeros((6, 6))
  for first in range(3):
    for second in range(first + 1, 3):
      matrix[first, second] = matrix[second, first] = second - first
      matrix[3 + first, 3 + second] = (
        matrix[3 + second, 3 + first]
      ) = 2 * (second - first)
  for first in range(3):
    for second in range(3):
      matrix[first, 3 + second] = matrix[3 + second, first] = (
        3 + second - first
      )
  result = toeplitz_low_rank_diagnostic(matrix, 3)
  assert result["relative_residual_frobenius"] == 0.0
  assert result["residual_rank_tolerance_1e_8"] == 0
