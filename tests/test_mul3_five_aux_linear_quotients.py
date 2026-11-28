from scripts.search_mul3_five_aux_linear_quotients import (
  linear_quotient_columns,
)


def test_linear_quotient_has_requested_one_dimensional_kernel():
  for direction in range(1, 64):
    pivot = (direction & -direction).bit_length() - 1
    basis = []
    for source in range(64):
      row = tuple(
        ((source >> index) & 1)
        ^ (((direction >> index) & 1) & ((source >> pivot) & 1))
        for index in range(6)
        if index != pivot
      )
      paired = source ^ direction
      paired_row = tuple(
        ((paired >> index) & 1)
        ^ (((direction >> index) & 1) & ((paired >> pivot) & 1))
        for index in range(6)
        if index != pivot
      )
      assert row == paired_row
      basis.append(row)
    assert len(set(basis)) == 32


def test_linear_quotient_columns_have_full_semantic_width():
  columns = linear_quotient_columns(0b101101)
  assert len(columns) == 5
  assert all(len(column) == 1 << 12 for column in columns)
