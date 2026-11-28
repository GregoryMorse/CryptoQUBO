from scripts.search_truncated_mul3x4_state_core import truncated_mul3x4_problem


def test_truncated_mul3x4_problem_dimensions_and_truth_count():
  table, columns = truncated_mul3x4_problem()
  assert len(table) == 1 << 10
  assert sum(table) == 8 * 16
  assert len(columns) == 7
  assert all(len(column) == 1 << 10 for column in columns)
