from __future__ import annotations

import itertools

from scripts.rank_maxq2_zero_sum_radices import (
  canonical_pair,
  canonical_relation_signature,
  enumerate_radix_classes,
  normalize_radix,
  signed_zero_relations,
)


def test_radix_signature_quotients_unit_scaling_and_coordinate_permutation():
  modulus = 17
  basis = (1, 2, 2, 3, 9)
  transformed = tuple(reversed([(7 * weight) % modulus for weight in basis]))
  assert normalize_radix(basis, modulus) == normalize_radix(transformed, modulus)
  assert canonical_relation_signature(
    basis, modulus
  ) == canonical_relation_signature(transformed, modulus)


def test_pair_canonicalization_preserves_relative_phase():
  modulus = 19
  left = (1, 1, 3, 4, 10)
  right = (1, 2, 2, 6, 8)
  expected = canonical_pair(left, right, modulus)
  for unit in range(1, modulus):
    inverse = pow(unit, -1, modulus)
    scaled_left = tuple(unit * weight % modulus for weight in left)
    scaled_right = tuple(inverse * weight % modulus for weight in right)
    assert canonical_pair(scaled_left, scaled_right, modulus) == expected
    assert canonical_pair(scaled_right, scaled_left, modulus) == expected


def test_independent_scaling_is_not_silently_quotiented_for_pairs():
  modulus = 19
  left = (1, 1, 3, 4, 10)
  right = (1, 2, 2, 6, 8)
  original = canonical_pair(left, right, modulus)
  phases = {
    canonical_pair(left, tuple(unit * value % modulus for value in right), modulus)
    for unit in range(1, modulus)
  }
  assert original in phases
  assert len(phases) > 1


def test_signed_relations_are_actual_subset_sum_collisions():
  modulus = 17
  basis = (1, 2, 2, 3, 9)
  for relation in signed_zero_relations(basis, modulus):
    assert sum(value * weight for value, weight in zip(relation, basis)) % modulus == 0
    assert next(value for value in relation if value) == 1


def test_p23_width5_unit_cover_class_count_is_reproducible():
  classes = enumerate_radix_classes(23, 5)
  assert len(classes) == 156
  assert classes == sorted(set(classes))
  assert all(len(basis) == 5 and all(basis) for basis in classes)
