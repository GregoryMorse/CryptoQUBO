import pytest

from scripts.search_mul3x4_eight_aux_alternating import eight_column_seed


def test_eight_column_seed_dimensions_and_coordinate_deletion():
  seed = eight_column_seed(4)
  assert len(seed) == 8
  assert all(len(column) == 1 << 14 for column in seed)


def test_eight_column_seed_rejects_invalid_coordinate():
  with pytest.raises(ValueError):
    eight_column_seed(9)
