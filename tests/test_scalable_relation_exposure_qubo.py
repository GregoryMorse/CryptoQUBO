import pytest

from compiler.scalable_relation_exposure_qubo import (
  synthesize_scalable_fixed_relation_qubo,
)


def test_scalable_relation_oracle_recovers_and():
  pytest.importorskip("gurobipy")
  result = synthesize_scalable_fixed_relation_qubo(
    lambda x, y, z: z == (x and y),
    3,
    (),
    time_limit=15,
    separator_time_limit=5,
    maximum_iterations=50,
    separation_batch_size=4,
  )
  assert result.status == "sat"
  assert result.auxiliary_count == 0
  assert result.coefficients is not None


def test_scalable_relation_oracle_accepts_integer_seed():
  result = synthesize_scalable_fixed_relation_qubo(
    lambda x, y, z: z == (x and y),
    3,
    (),
    initial_coefficients=(0, 0, 0, 3, 1, -2, -2),
    time_limit=15,
    separator_time_limit=5,
  )
  assert result.status == "sat"
  assert result.iterations == 0


def test_scalable_relation_oracle_validates_columns():
  with pytest.raises(ValueError, match="2\\*\\*input_count"):
    synthesize_scalable_fixed_relation_qubo(
      (True,) * 4,
      2,
      ((0, 1),),
      maximum_iterations=1,
    )
