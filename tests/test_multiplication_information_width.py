from compiler.multiplication_information_width import (
  interior_carry_mdd_measurement,
  interior_carry_transition,
)


def test_interior_carry_transition_is_closed():
  for m in range(1, 9):
    assert {
      interior_carry_transition(m, carry, population)[1]
      for carry in range(m)
      for population in range(m + 1)
    } == set(range(m))


def test_m4_two_column_information_exposure_gap():
  measured = interior_carry_mdd_measurement(4, 2)
  assert measured.boundary_state_count == 4
  assert measured.boundary_state_bits == 2
  assert measured.internal_information_bits == 2
  assert measured.separate_column_exposure_upper_bound == 8
  assert measured.product_balance_exposure_upper_bound == 7
  assert measured.best_constructive_exposure_upper_bound == 7
  assert measured.exposure_upper_bound_per_column == 3.5
  assert len(set(measured.zero_continuation_signatures)) == 4


def test_abstract_block_transition_count_is_functional():
  measured = interior_carry_mdd_measurement(3, 3)
  assert measured.abstract_block_transition_count == 3 * 4 ** 3
  assert len(measured.boundary_states) == 4
  assert all(states == (0, 1, 2) for states in measured.boundary_states)
