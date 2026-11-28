from compiler.monomial_dag_rewriting import (
  binary_modular_square_circuit,
  rewrite_exposed_xor_quotients,
  synthesize_monomial_dag,
)
from compiler.generalized_gate_qubo import (
  GateInput,
  GeneralizedGate,
  GeneralizedGateCircuit,
  compile_generalized_gate_qubo,
)


def test_factoring_recovers_shared_distributive_cone():
  # y = ab OR ac = a AND (b OR c).  The unfactored SOP needs both
  # product wires; the factored circuit needs only the internal OR wire.
  values = tuple(
    int(bool(row & 1) and bool((row >> 1) & 1 or (row >> 2) & 1))
    for row in range(8)
  )
  result = synthesize_monomial_dag(
    3, values, 1, trials=8, seed=4
  )
  assert result.status == "sat"
  assert result.circuit is not None
  assert result.compiled is not None
  assert result.compiled.auxiliary_variables <= 1
  for row, expected in enumerate(values):
    bits = tuple((row >> bit) & 1 for bit in range(3))
    assert result.circuit.evaluate(bits) == (expected,)


def test_rewriting_handles_partial_truth_tables():
  values = (0, 1, None, 0)
  result = synthesize_monomial_dag(
    2, values, 1, trials=4, seed=1
  )
  assert result.status == "sat"
  for row, expected in enumerate(values):
    if expected is None:
      continue
    bits = tuple((row >> bit) & 1 for bit in range(2))
    assert result.circuit.evaluate(bits) == (expected,)


def test_rewriting_preserves_constant_output_coordinates():
  values = (0, 1, 0, 1)
  result = synthesize_monomial_dag(
    2, values, 2, trials=4, seed=2
  )
  assert result.status == "sat"
  for row, expected in enumerate(values):
    bits = tuple((row >> bit) & 1 for bit in range(2))
    assert result.circuit.evaluate(bits) == (
      expected & 1, (expected >> 1) & 1
    )


def test_wallace_square_circuit_is_exact_and_polynomial_size():
  for width in range(1, 8):
    circuit = binary_modular_square_circuit(width)
    assert len(circuit.gates) <= 4 * width * width
    for value in range(1 << width):
      inputs = tuple((value >> bit) & 1 for bit in range(width))
      actual = sum(
        bit << output
        for output, bit in enumerate(circuit.evaluate(inputs))
      )
      assert actual == value * value % (1 << width)


def test_truth_signature_rewrite_folds_majority_cone_into_xor_carry():
  inputs = tuple(GateInput(name) for name in ("a", "b", "c"))
  circuit = GeneralizedGateCircuit(
    ("a", "b", "c"),
    ("sum", "carry"),
    (
      GeneralizedGate("ab", "and", inputs[:2]),
      GeneralizedGate("ac", "and", (inputs[0], inputs[2])),
      GeneralizedGate("bc", "and", inputs[1:]),
      GeneralizedGate(
        "majority",
        "or",
        tuple(GateInput(name) for name in ("ab", "ac", "bc")),
      ),
      GeneralizedGate("parity", "xor", inputs),
    ),
    (GateInput("parity"), GateInput("majority")),
  )
  assert compile_generalized_gate_qubo(circuit).auxiliary_variables == 5

  rewritten = rewrite_exposed_xor_quotients(circuit)
  compiled = compile_generalized_gate_qubo(rewritten)
  assert compiled.auxiliary_variables == 0
  assert len(rewritten.gates) == 1
  assert rewritten.gates[0].auxiliary_outputs
  for value in range(8):
    bits = tuple((value >> bit) & 1 for bit in range(3))
    assert rewritten.evaluate(bits) == (
      sum(bits) & 1,
      sum(bits) >> 1,
    )
