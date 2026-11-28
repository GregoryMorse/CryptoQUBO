from compiler.zero_auxiliary_gate_qubo import (
  synthesize_zero_auxiliary_gate_qubo,
)


def _symmetric_truth(inputs: int, accepted: set[int]) -> tuple[int, ...]:
  return tuple(
    int(row.bit_count() in accepted) for row in range(1 << inputs)
  )


def test_identity_and_not_recover_exact_equality_cells():
  identity = synthesize_zero_auxiliary_gate_qubo((0, 1))
  inverted = synthesize_zero_auxiliary_gate_qubo((1, 0))
  assert identity.status == inverted.status == "sat"
  assert identity.maximum_absolute_coefficient == 2
  assert inverted.maximum_absolute_coefficient == 2
  assert identity.verify() and inverted.verify()


def test_and_and_majority_have_proven_minimum_coefficient_three():
  conjunction = synthesize_zero_auxiliary_gate_qubo(
    _symmetric_truth(2, {2})
  )
  majority = synthesize_zero_auxiliary_gate_qubo(
    _symmetric_truth(3, {2, 3})
  )
  assert conjunction.status == majority.status == "sat"
  assert conjunction.maximum_absolute_coefficient == 3
  assert majority.maximum_absolute_coefficient == 3
  assert conjunction.verify() and majority.verify()


def test_two_input_xor_is_globally_impossible_without_auxiliary():
  parity = _symmetric_truth(2, {1})
  result = synthesize_zero_auxiliary_gate_qubo(parity)
  assert result.status == "unsat"
  assert result.coefficients is None
  assert "every coefficient scale" in result.message


def test_coefficient_cap_proves_bounded_infeasibility():
  conjunction = _symmetric_truth(2, {2})
  result = synthesize_zero_auxiliary_gate_qubo(
    conjunction, coefficient_cap=2,
  )
  assert result.status == "unsat"
  assert "max-|Q| <= 2" in result.message
