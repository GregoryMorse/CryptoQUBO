import numpy as np

from scripts.search_fixed_radix_transversal_benders import (
  make_bits_features,
  selected_identity,
  semantic_groups,
  zero_transversal,
)


def test_semantic_groups_are_complete_and_disjoint_for_p5_binary_radices():
  bits, _features = make_bits_features(6)
  valid, groups = semantic_groups(5, (1, 2, 4), (1, 2, 4), bits)
  assert len(groups) == 4
  assert all(len(group) > 0 for group in groups)
  flattened = np.concatenate(groups)
  assert len(flattened) == len(set(map(int, flattened)))
  assert set(map(int, flattened)) == set(map(int, valid))


def test_selected_identity_is_order_independent():
  assert selected_identity((10, 4, 8)) == selected_identity((8, 10, 4))
  assert selected_identity((10, 4, 8)) != selected_identity((10, 4, 9))


def test_zero_transversal_selects_one_zero_per_group():
  features = np.eye(4)
  groups = (np.asarray([0, 1]), np.asarray([2, 3]))
  assert zero_transversal(features, groups, (0, 1, 1, 0)) == (0, 3)
  assert zero_transversal(features, groups, (1, 1, 1, 0)) is None
