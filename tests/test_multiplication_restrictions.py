import pytest

from compiler.multiplication_restrictions import (
  MultiplicationBoundEvidence,
  is_multiplication_restriction,
  propagate_multiplication_restriction_bounds,
)


def test_restriction_order_allows_operand_exchange():
  assert is_multiplication_restriction((3, 4), (4, 4))
  assert is_multiplication_restriction((4, 3), (5, 4))
  assert is_multiplication_restriction((2, 9), (10, 3))
  assert not is_multiplication_restriction((3, 4), (2, 10))


def test_bounds_propagate_in_the_correct_directions_with_provenance():
  lower = MultiplicationBoundEvidence((3, 4), 6, "core-34-q5")
  upper = MultiplicationBoundEvidence((4, 5), 9, "tile-45-q9")
  bounds = propagate_multiplication_restriction_bounds(
    ((3, 3), (4, 4), (4, 5)),
    lower_bounds=(lower,),
    upper_bounds=(upper,),
  )
  by_shape = {bound.shape: bound for bound in bounds}
  assert by_shape[3, 3].lower is None
  assert by_shape[3, 3].upper == 9
  assert by_shape[4, 4].lower == 6
  assert by_shape[4, 4].upper == 9
  assert by_shape[4, 4].lower_source.certificate == "core-34-q5"


def test_inconsistent_evidence_is_rejected():
  with pytest.raises(ValueError):
    propagate_multiplication_restriction_bounds(
      ((4, 4),),
      lower_bounds=(MultiplicationBoundEvidence((3, 4), 7, "lower"),),
      upper_bounds=(MultiplicationBoundEvidence((4, 5), 6, "upper"),),
    )
