from scripts.search_low3_multiplication_state_core import (
  low3_linear_quotient_columns,
  low3_rank_four_quotient_columns,
  low3_multiplication_problem,
)
from compiler.multiplication_window_qubo import low_three_column_six_state_tile


def test_low3_multiplication_problem_and_six_state_seed():
  table, columns = low3_multiplication_problem()
  assert len(table) == 1 << 9
  assert sum(table) == 64
  assert len(columns) == 6
  assert all(len(column) == 1 << 9 for column in columns)
  assert len({column for column in columns}) == 6
  tile = low_three_column_six_state_tile()
  for first in range(8):
    for second in range(8):
      row = (first << 6) | (second << 3) | ((first * second) & 7)
      assert table[row]
      carry = columns[0][row] | (columns[1][row] << 1)
      low_total = sum(
        (
          ((first >> left) & 1) & ((second >> right) & 1)
        ) << (left + right)
        for left in range(3)
        for right in range(3)
        if left + right < 3
      )
      assert carry == low_total >> 3
      semantic = (
        tuple(first >> bit & 1 for bit in range(3))
        + tuple(second >> bit & 1 for bit in range(3))
        + tuple((first * second) >> bit & 1 for bit in range(3))
      )
      state = tuple(column[row] for column in columns)
      assert tile.energy(semantic + state) == 0


def test_all_low3_rank_five_linear_quotients_have_five_coordinates():
  for direction in range(1, 64):
    quotient = low3_linear_quotient_columns(direction)
    assert len(quotient) == 5
    assert all(len(column) == 1 << 9 for column in quotient)

  for direction in range(1, 32):
    quotient = low3_rank_four_quotient_columns(direction)
    assert len(quotient) == 4
    assert all(len(column) == 1 << 9 for column in quotient)
