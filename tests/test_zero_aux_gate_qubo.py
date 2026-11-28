import pytest

from compiler.zero_aux_gate_qubo import synthesize_symmetric_gate_zero_aux


def _solve(*args):
  try:
    return synthesize_symmetric_gate_zero_aux(
      *args, timeout_per_gauge=5, threads=1,
    )
  except Exception as error:
    if error.__class__.__name__ == "GurobiError" and "license" in str(error).lower():
      pytest.skip("licensed Gurobi is unavailable in the sandbox")
    raise


def test_two_input_and_is_direct_at_coefficient_two():
  result = _solve(2, (2,))
  assert result.status == "sat"
  assert result.maximum_absolute_coefficient == 2
  assert result.verify()


def test_three_input_majority_is_direct_at_coefficient_two():
  result = _solve(3, (2, 3))
  assert result.status == "sat"
  assert result.maximum_absolute_coefficient == 2
  assert result.verify()


def test_three_input_xor_has_no_direct_qubo():
  result = _solve(3, (1, 3))
  assert result.status == "unsat"
