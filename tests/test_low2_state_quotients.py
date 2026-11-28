from scripts.exhaust_low2_state_quotients import (
  low2_multiplication_problem,
  low2_quotient_column,
)


def test_low2_state_problem_and_all_three_quotients():
  table, columns = low2_multiplication_problem()
  assert len(table) == 64 and sum(table) == 16
  assert len(columns) == 2
  for direction in (1, 2, 3):
    column = low2_quotient_column(direction)
    assert len(column) == 64
    assert any(column) and not all(column)
