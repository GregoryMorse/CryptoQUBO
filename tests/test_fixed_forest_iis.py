import pytest

import numpy as np

from scripts.analyze_fixed_forest_iis import (
  cut_coverage,
  logic_cut,
  sample_forests,
)


def test_logic_cut_is_canonical_and_strict():
  rows, rhs = logic_cut([7, 3, 7, 5])
  assert rows == (3, 5, 7)
  assert rhs == 2


def test_logic_cut_rejects_empty_core():
  with pytest.raises(ValueError):
    logic_cut([])


def test_cut_coverage_counts_all_free_group_choices():
  groups = (np.asarray([1, 2]), np.asarray([3, 4, 5]), np.asarray([6, 7]))
  result = cut_coverage(groups, [2, 4])
  assert result["total_forests"] == 12
  assert result["forests_eliminated"] == 2
  assert result["fraction_eliminated"] == pytest.approx(1 / 6)


def test_sample_forests_have_one_row_per_nonzero_residue():
  forests = sample_forests(pairs=2, forests_per_pair=2, seed=4)
  assert len(forests) == 5
  for _left, _right, representatives, _label in forests:
    assert len(representatives) == 22
    assert len(set(representatives)) == 22
