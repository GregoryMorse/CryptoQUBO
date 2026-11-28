from __future__ import annotations

import pytest

from compiler.bounded_symmetric_gate_qubo import (
  synthesize_bounded_symmetric_gate_portfolio,
  synthesize_bounded_symmetric_gate_qubo,
)


def test_argument_validation():
  with pytest.raises(ValueError):
    synthesize_bounded_symmetric_gate_qubo(2, (1,), 0, 0)
  with pytest.raises(ValueError):
    synthesize_bounded_symmetric_gate_qubo(
      2, (1,), 0, 2, input_complement_count=3
    )


@pytest.mark.skipif(
  __import__("importlib").util.find_spec("gurobipy") is None,
  reason="Gurobi is optional",
)
def test_exact_and_majority_controls():
  try:
    and_gate = synthesize_bounded_symmetric_gate_portfolio(
      2, (2,), 0, 2, timeout_per_gauge=5
    )
    majority = synthesize_bounded_symmetric_gate_portfolio(
      3, (2, 3), 1, 2, timeout_per_gauge=5
    )
  except Exception as error:
    if "license" in str(error).lower() or "user name mismatch" in str(error).lower():
      pytest.skip(str(error))
    raise
  assert and_gate.status == "sat" and and_gate.verify()
  assert and_gate.maximum_absolute_coefficient <= 2
  assert majority.status == "sat" and majority.verify()
  assert majority.maximum_absolute_coefficient <= 2
