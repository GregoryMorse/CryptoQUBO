from scripts.search_p23_compact_maxq2_radices import (
  canonical_oriented_pair,
  candidates,
  expand,
  forest_representatives,
  guided_representatives,
  production_anchor,
  production_anchor_zero_rows,
  anchored_expansions,
)
import random
import numpy as np


def test_unequal_width_canonicalization_preserves_orientation():
  left, right = canonical_oriented_pair((1, 2, 4, 8, 16), (1, 1, 2, 4, 8, 16))
  assert len(left) == 5
  assert len(right) == 6


def test_expansion_uses_only_nonzero_modular_weights():
  result = expand((1, 2, 4, 8, 11), 7, random.Random(4))
  assert len(result) == 7
  assert all(1 <= value < 23 for value in result)


def test_candidate_generator_starts_and_preserves_widths():
  row = next(candidates(5, 6, 9, 1, 0))
  assert len(row["left_basis"]) == 5
  assert len(row["right_basis"]) == 6


def test_forest_representatives_choose_one_distinct_edge_per_unit():
  left_basis = (1, 2, 3, 6, 12)
  right_basis = (1, 2, 3, 6, 12, 12)
  def bits(width):
    words = np.arange(1 << width, dtype=np.uint64)
    shifts = np.arange(width, dtype=np.uint64)
    return ((words[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  rows = forest_representatives(
    left_basis, right_basis, bits(5), bits(6), random.Random(1), 0
  )
  assert len(rows) == 22
  assert len(set(rows)) == 22


def test_guided_representatives_choose_one_row_per_group():
  features = np.asarray([[1, 1], [1, 0], [0, 1], [1, 1]])
  groups = (np.asarray([0, 1]), np.asarray([2, 3]))
  energies = np.asarray([2.0, 0.2, 0.1, 1.5])
  assert guided_representatives(features, groups, energies, 1, 4) == (1, 2)


def test_production_anchor_and_one_bit_expansions():
  left, right = production_anchor()
  assert left == (1, 2, 4, 6, 10)
  assert right == (1, 2, 4, 8, 8)
  rows = anchored_expansions(5, 6)
  assert len(rows) == 22
  assert all(len(a) == 5 and len(b) == 6 for a, b in rows)
  zero_rows = production_anchor_zero_rows(5, 6)
  assert len(zero_rows) == 22
  assert len(set(zero_rows)) == 22
