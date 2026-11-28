import pytest

from compiler.multibit_refinement_cegar_qubo import MultiBitRefinementConflict
from scripts.search_multiplication_core_cegar import (
  factor_pair_for_row,
  multiplication_rows,
  select_core_rows,
)
from scripts.search_mul3x4_six_aux_alternating import six_perfect_hash_seed


def test_multiplication_rows_round_trip_factor_pairs():
  rows = multiplication_rows(3, 4)
  assert len(rows) == 128
  assert tuple(factor_pair_for_row(row, 3, 4) for row in rows) == tuple(
    (first, second) for first in range(8) for second in range(16)
  )


def test_core_selection_prefers_small_repeated_conflict_supports():
  rows = multiplication_rows(2, 2)
  conflicts = (
    MultiBitRefinementConflict(((rows[3], 0), (rows[5], 1)), ()),
    MultiBitRefinementConflict(((rows[3], 2), (rows[5], 3)), ()),
    MultiBitRefinementConflict(
      ((rows[1], 0), (rows[2], 0), (rows[7], 0)), ()
    ),
  )
  assert select_core_rows(rows, conflicts, 2) == tuple(sorted((rows[3], rows[5])))


def test_core_selection_validates_size():
  rows = multiplication_rows(2, 2)
  with pytest.raises(ValueError):
    select_core_rows(rows, (), 0)
  with pytest.raises(ValueError):
    select_core_rows(rows, (), len(rows) + 1)


def test_closure_selection_retains_whole_supports_and_is_reproducible():
  valid = tuple(range(12))
  conflicts = tuple(
    MultiBitRefinementConflict(tuple((row, 0) for row in support), ())
    for support in ((0, 1, 2), (0, 1, 3), (0, 1, 4), (5, 6))
  )
  first = select_core_rows(valid, conflicts, 4, strategy="closure", seed=9)
  second = select_core_rows(valid, conflicts, 4, strategy="closure", seed=9)
  assert first == second
  assert sum(
    {row for row, _label in conflict.choices} <= set(first)
    for conflict in conflicts
  ) >= 2


def test_three_by_four_perfect_hash_seed_has_six_full_columns():
  for omitted in range(7):
    columns = six_perfect_hash_seed(omitted, 17)
    assert len(columns) == 6
    assert all(len(column) == 1 << 14 for column in columns)
