from scripts.exhaust_diagonal_transition_linear_quotients import (
  quotient_columns,
)


def test_all_rank_two_quotients_have_two_coordinates():
  columns = (
    (0, 0, 1, 1, 0, 0, 1, 1),
    (0, 1, 0, 1, 0, 1, 0, 1),
    (0, 0, 0, 0, 1, 1, 1, 1),
  )
  results = [quotient_columns(columns, direction) for direction in range(1, 8)]
  assert all(len(result) == 2 for result in results)
  assert all(len(column) == 8 for result in results for column in result)
  assert len(set(results)) == 7
