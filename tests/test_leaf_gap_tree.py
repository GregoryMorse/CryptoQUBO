from __future__ import annotations

import pytest

from scripts.construct_leaf_gap_tree import (
  append_gap_bases,
  balanced_gap_basis,
  balanced_target_path,
  canonicalize_certificate_coordinates,
  complete_append_basis_pairs,
  complete_append_options,
  endpoint_append_basis_pairs,
  endpoint_append_options,
  known_basis_certificate,
  root_certificate,
  subset_residues,
)


@pytest.mark.parametrize("left_width", (1, 2))
@pytest.mark.parametrize("right_width", (1, 2))
def test_canonical_modulus_two_roots_are_verified_maxq2(
  left_width, right_width,
):
  certificate = root_certificate(left_width, right_width)
  assert certificate["status"] == "sat"
  assert certificate["modulus"] == 2
  assert certificate["left_basis"] == [1] * left_width
  assert certificate["right_basis"] == [1] * right_width
  assert certificate["max_abs_coefficient"] <= 2


def test_append_gap_checks_actual_modular_interface_coverage():
  minimal = root_certificate(1, 1)
  assert append_gap_bases(minimal, 3) == ((1, 1), (1, 1))
  assert append_gap_bases(minimal, 5) is None

  redundant = root_certificate(2, 2)
  assert append_gap_bases(redundant, 5) == ((1, 1, 3), (1, 1, 3))
  assert subset_residues((1, 1, 3), 5) == set(range(5))


def test_append_gap_rejects_outside_doubling_band():
  assert append_gap_bases(root_certificate(2, 2), 6) is None


def test_known_p23_tower_basis_is_reverified_and_enriched():
  certificate = known_basis_certificate(
    23, (1, 1, 3, 6, 12), (1, 1, 3, 6, 12),
  )
  assert certificate is not None
  assert certificate["max_abs_coefficient"] == 12
  assert certificate["method"] == "reverified-exact-basis-census-enrichment"


@pytest.mark.parametrize("modulus", range(2, 129))
def test_balanced_gap_basis_is_logarithmic_and_covers_interface(modulus):
  basis = balanced_gap_basis(modulus)
  assert sum(basis) == modulus - 1
  assert subset_residues(basis, modulus) == set(range(modulus))
  assert len(basis) <= modulus.bit_length()


def test_balanced_paths_recover_the_observed_towers():
  assert balanced_target_path(23) == (3, 6, 12, 23)
  assert balanced_gap_basis(23) == (1, 1, 3, 6, 11)
  assert balanced_target_path(41) == (3, 6, 11, 21, 41)
  assert balanced_gap_basis(41) == (1, 1, 3, 5, 10, 20)


def test_odd_boundary_uses_ceiling_parent_without_a_subset_sum_gap():
  assert balanced_target_path(51) == (4, 7, 13, 26, 51)
  assert balanced_gap_basis(51) == (1, 2, 3, 6, 13, 25)
  assert 12 in subset_residues(balanced_gap_basis(51), 51)


def test_endpoint_append_includes_both_compact_families():
  assert endpoint_append_options((1, 1), 5) == (
    (1, 1, 2),
    (1, 1, 3),
  )


def test_endpoint_append_allows_asymmetric_side_choices():
  source = {"left_basis": [1, 1], "right_basis": [1, 2]}
  pairs = endpoint_append_basis_pairs(source, 5)
  assert ((1, 1, 2), (1, 2, 1)) in pairs
  assert ((1, 1, 3), (1, 2, 2)) in pairs
  assert len(pairs) == 4


def test_endpoint_append_orders_shared_radices_before_asymmetric_pairs():
  source = {"left_basis": [1, 1], "right_basis": [1, 1]}
  pairs = endpoint_append_basis_pairs(source, 5)
  assert pairs[:2] == (
    ((1, 1, 2), (1, 1, 2)),
    ((1, 1, 3), (1, 1, 3)),
  )
  assert len(pairs) == 4


def test_complete_append_enumerates_full_valid_interval():
  assert complete_append_options((1, 2), 5) == (
    (1, 2, 1), (1, 2, 2), (1, 2, 3), (1, 2, 4),
  )
  assert endpoint_append_options((1, 2), 5) == ((1, 2, 1), (1, 2, 2))


def test_complete_append_pair_product_is_independent():
  source = {"left_basis": (1, 2), "right_basis": (1, 1)}
  pairs = complete_append_basis_pairs(source, 5)
  assert len(pairs) == 8
  assert ((1, 2, 4), (1, 1, 3)) in pairs


def test_coordinate_canonicalization_preserves_verified_root():
  canonical = canonicalize_certificate_coordinates(root_certificate(2, 1))
  assert canonical["left_basis"] == [1, 1]
  assert canonical["right_basis"] == [1]
  assert canonical["coordinate_canonical"] is True
