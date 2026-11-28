from compiler.generalized_gate_qubo import (
  GateInput,
  GeneralizedGate,
  GeneralizedGateCircuit,
)
from compiler.seeded_generalized_gate_synthesis import (
  improve_generalized_gate_incumbent,
)


def _redundant_xor_seed() -> GeneralizedGateCircuit:
  return GeneralizedGateCircuit(
    ("x0", "x1"),
    ("y0",),
    (
      GeneralizedGate(
        "g0", "and", (GateInput("x0"), GateInput("x1")),
      ),
      GeneralizedGate(
        "g1", "xor", (GateInput("x0"), GateInput("x1")),
      ),
    ),
    (GateInput("g1"),),
  )


def test_seeded_search_improves_then_proves_family_optimal():
  allowed = tuple(((row.bit_count() & 1),) for row in range(4))
  seed = _redundant_xor_seed()
  assert seed.cost.total_auxiliaries == 2

  result = improve_generalized_gate_incumbent(
    2, 1, allowed, seed, max_gates=2,
  )

  assert result.status == "optimal"
  assert result.family_optimal
  assert result.initial_cost == 2
  assert result.final_cost == 1
  assert result.improvement_rounds == 1
  for row in range(4):
    bits = tuple((row >> bit) & 1 for bit in range(2))
    assert result.circuit.evaluate(bits) == allowed[row]


def test_seed_must_already_implement_the_relation():
  allowed = tuple(((row & 1),) for row in range(4))
  try:
    improve_generalized_gate_incumbent(
      2, 1, allowed, _redundant_xor_seed(), max_gates=2,
    )
  except ValueError as error:
    assert "incumbent violates" in str(error)
  else:
    raise AssertionError("an invalid incumbent was accepted")
