from itertools import product

from compiler.generalized_gate_qubo import (
  GateInput,
  GeneralizedGate,
  GeneralizedGateCircuit,
  compile_generalized_gate_qubo,
)
from compiler.rectangular_multiplication_circuit import (
  rectangular_factoring_qubo,
  rectangular_multiplier_circuit,
)


def _two_bit_square_multiplier():
  gates = (
    GeneralizedGate("p0", "and", (GateInput("a0"), GateInput("b0"))),
    GeneralizedGate("u", "and", (GateInput("a1"), GateInput("b0"))),
    GeneralizedGate("v", "and", (GateInput("a0"), GateInput("b1"))),
    GeneralizedGate("p1", "xor", (GateInput("u"), GateInput("v"))),
    GeneralizedGate("c", "and", (GateInput("u"), GateInput("v"))),
    GeneralizedGate("w", "and", (GateInput("a1"), GateInput("b1"))),
    GeneralizedGate("p2", "xor", (GateInput("w"), GateInput("c"))),
    GeneralizedGate("p3", "and", (GateInput("w"), GateInput("c"))),
  )
  return GeneralizedGateCircuit(
    ("a0", "a1", "b0", "b1"),
    ("p0_out", "p1_out", "p2_out", "p3_out"),
    gates,
    tuple(GateInput(f"p{bit}") for bit in range(4)),
  )


def test_rectangular_composition_computes_every_two_by_M_product():
  square = _two_bit_square_multiplier()
  for long_bits in range(2, 8):
    circuit, stats = rectangular_multiplier_circuit(square, long_bits)
    assert stats.blocks == (long_bits + 1) // 2
    for left, right_bits in product(range(4), range(1 << long_bits)):
      inputs = {
        **{f"a{bit}": (left >> bit) & 1 for bit in range(2)},
        **{
          f"b{bit}": (right_bits >> bit) & 1
          for bit in range(long_bits)
        },
      }
      output = sum(
        value << bit for bit, value in enumerate(circuit.evaluate(inputs))
      )
      assert output == left * right_bits


def test_rectangular_composition_has_linear_stitching_and_compiles_to_qubo():
  square = _two_bit_square_multiplier()
  previous = 0
  for long_bits in (2, 4, 8, 16):
    circuit, stats = rectangular_multiplier_circuit(square, long_bits)
    assert stats.square_circuit_copies == (long_bits + 1) // 2
    assert stats.operand_copy_gates == 2 * (stats.blocks - 1)
    assert stats.stitching_gates <= 5 * long_bits
    assert stats.total_gates >= previous
    previous = stats.total_gates
    qubo = compile_generalized_gate_qubo(circuit)
    assert qubo.auxiliary_variables == stats.total_auxiliary_variables
    assert len(qubo.quadratic) <= 20 * stats.total_gates
    assert max(map(abs, qubo.linear)) <= 12


def test_rectangular_factoring_qubo_projects_exactly_for_two_bits():
  qubo, stats = rectangular_factoring_qubo(
    _two_bit_square_multiplier(), 2, 6
  )
  assert stats.blocks == 1
  assert qubo.semantic_variables == 4
  assert not any(name.startswith("y") for name in qubo.variables)
  for left, right in product(range(4), repeat=2):
    semantic = tuple((left >> bit) & 1 for bit in range(2)) + tuple(
      (right >> bit) & 1 for bit in range(2)
    )
    minimum = min(
      qubo.energy(semantic + auxiliary)
      for auxiliary in product((0, 1), repeat=qubo.auxiliary_variables)
    )
    assert (minimum == 0) == (left * right == 6)
