from scripts.search_contextual_multiplication_extension import (
  contextual_extension_problem,
)


def test_contextual_width_three_by_four_problem_dimensions():
  table, care, carries = contextual_extension_problem(3, 4)
  assert len(table) == len(care) == 1 << 17
  assert len(carries) == 3
  assert all(len(column) == 1 << 17 for column in carries)
  assert any(care) and not all(care)


def test_contextual_width_four_by_three_problem_dimensions():
  table, care, carries = contextual_extension_problem(4, 3)
  assert len(table) == len(care) == 1 << 15
  assert len(carries) == 2


def test_stable_coordinate_context_adds_one_semantic_bit():
  table, care, carries = contextual_extension_problem(
    3, 4, include_stable_coordinate=True
  )
  assert len(table) == len(care) == 1 << 18
  assert len(carries) == 3


def test_three_invariant_core_coordinates_add_three_semantic_bits():
  table, care, carries = contextual_extension_problem(
    3, 4, core_state_coordinates=(0, 3, 5)
  )
  assert len(table) == len(care) == 1 << 20
  assert len(carries) == 3
