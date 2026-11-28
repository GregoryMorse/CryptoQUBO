from itertools import product

from compiler.generalized_gate_qubo import (
  GateInput,
  GeneralizedGate,
  GeneralizedGateCircuit,
  and_or_gate_auxiliaries,
  compile_generalized_gate_qubo,
  fix_compiled_qubo_variables,
  xor_gate_auxiliaries,
)


def test_exact_gate_cost_staircases():
  assert [and_or_gate_auxiliaries(n) for n in range(2, 17)] == [
    0, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3
  ]
  assert [xor_gate_auxiliaries(n) for n in range(2, 17)] == [
    1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 4
  ]


def test_fixing_predicate_output_produces_direct_relation_qubo():
  circuit = GeneralizedGateCircuit(
    ("a", "b"),
    ("predicate",),
    (
      GeneralizedGate(
        "g0", "and", (GateInput("a"), GateInput("b"))
      ),
    ),
    (GateInput("g0"),),
  )
  compiled = compile_generalized_gate_qubo(circuit)
  fixed = fix_compiled_qubo_variables(compiled, {"predicate": 1})
  assert fixed.variables == ("a", "b")
  assert fixed.semantic_variables == 2
  assert fixed.auxiliary_variables == 0
  for a, b in product((0, 1), repeat=2):
    energy = fixed.energy((a, b))
    assert (energy == 0) == bool(a and b)


def test_arbitrary_depth_reuse_and_exact_auxiliary_accounting():
  circuit = GeneralizedGateCircuit(
    ("a", "b", "c", "d"),
    ("y0", "y1"),
    (
      GeneralizedGate(
        "g0", "and", tuple(GateInput(name) for name in ("a", "b", "c", "d"))
      ),
      GeneralizedGate(
        "g1", "xor", (GateInput("g0"), GateInput("a"), GateInput("b"))
      ),
      GeneralizedGate(
        "g2", "or", (GateInput("g0"), GateInput("c", True))
      ),
    ),
    (GateInput("g1"), GateInput("g2")),
  )
  # g0 is shared and internal; g1/g2 alias semantic outputs. Local gate costs
  # are 1 + 1 + 0.
  assert circuit.cost.internal_gate_outputs == 1
  assert circuit.cost.gate_quadratization_auxiliaries == 2
  assert circuit.cost.total_auxiliaries == 3
  for value in range(16):
    a, b, c, d = tuple((value >> bit) & 1 for bit in range(4))
    g0 = a & b & c & d
    assert circuit.evaluate((a, b, c, d)) == (
      g0 ^ a ^ b,
      g0 | (1 - c),
    )


def test_complemented_edges_make_not_free():
  circuit = GeneralizedGateCircuit(
    ("a", "b"),
    ("y",),
    (
      GeneralizedGate(
        "g", "and", (GateInput("a", True), GateInput("b")),
        output_inverted=True,
      ),
    ),
    (GateInput("g"),),
  )
  assert circuit.cost.total_auxiliaries == 0
  assert [
    circuit.evaluate(((value >> 0) & 1, (value >> 1) & 1))[0]
    for value in range(4)
  ] == [1, 1, 0, 1]


def test_sparse_compiler_is_ideal_and_matches_the_exact_score():
  circuit = GeneralizedGateCircuit(
    ("a", "b", "c", "d"),
    ("y0", "y1"),
    (
      GeneralizedGate(
        "g0", "and", tuple(GateInput(name) for name in ("a", "b", "c", "d"))
      ),
      GeneralizedGate(
        "g1", "xor", (GateInput("g0"), GateInput("a"), GateInput("b"))
      ),
      GeneralizedGate(
        "g2", "or", (GateInput("g0"), GateInput("c", True))
      ),
    ),
    (GateInput("g1"), GateInput("g2")),
  )
  qubo = compile_generalized_gate_qubo(circuit)
  assert qubo.auxiliary_variables == circuit.cost.total_auxiliaries == 3
  assert qubo.semantic_variables == 6

  for inputs in product((0, 1), repeat=4):
    expected = circuit.evaluate(inputs)
    for outputs in product((0, 1), repeat=2):
      energies = tuple(
        qubo.energy(inputs + outputs + auxiliaries)
        for auxiliaries in product((0, 1), repeat=qubo.auxiliary_variables)
      )
      assert (min(energies) == 0) == (outputs == expected)
      assert min(energies) >= 0


def test_affine_output_bindings_compile_without_auxiliaries():
  circuit = GeneralizedGateCircuit(
    ("x0", "x1", "x2"),
    ("y0", "y1", "y2"),
    (),
    (GateInput("x0"), GateInput("x2"), GateInput("x1", True)),
  )
  qubo = compile_generalized_gate_qubo(circuit)
  assert qubo.auxiliary_variables == 0
  for inputs in product((0, 1), repeat=3):
    expected = circuit.evaluate(inputs)
    for outputs in product((0, 1), repeat=3):
      assert qubo.energy(inputs + outputs) == (
        0 if outputs == expected else sum(
          first != second for first, second in zip(outputs, expected)
        )
      )


def test_exposed_xor_quotient_is_a_free_semantic_carry():
  circuit = GeneralizedGateCircuit(
    ("a", "b", "carry_in"),
    ("sum", "carry_out"),
    (
      GeneralizedGate(
        "parity",
        "xor",
        tuple(GateInput(name) for name in ("a", "b", "carry_in")),
        auxiliary_outputs=("quotient",),
      ),
    ),
    (GateInput("parity"), GateInput("quotient")),
  )
  assert circuit.cost.total_auxiliaries == 0
  qubo = compile_generalized_gate_qubo(circuit)
  assert qubo.auxiliary_variables == 0

  for inputs in product((0, 1), repeat=3):
    expected_sum = sum(inputs) & 1
    expected_carry = sum(inputs) >> 1
    assert circuit.evaluate(inputs) == (expected_sum, expected_carry)
    for outputs in product((0, 1), repeat=2):
      energy = qubo.energy(inputs + outputs)
      assert (energy == 0) == (
        outputs == (expected_sum, expected_carry)
      )
      assert energy >= 0


def test_all_generalized_gate_families_compile_exactly_through_fanin_seven():
  for operation in ("and", "or", "xor", "xnor"):
    for fanin in range(2, 8):
      names = tuple(f"x{index}" for index in range(fanin))
      circuit = GeneralizedGateCircuit(
        names,
        ("y",),
        (
          GeneralizedGate(
            "g",
            operation,
            tuple(
              GateInput(name, index % 2 == 1)
              for index, name in enumerate(names)
            ),
            output_inverted=fanin % 2 == 1,
          ),
        ),
        (GateInput("g"),),
      )
      qubo = compile_generalized_gate_qubo(circuit)
      assert qubo.auxiliary_variables == circuit.cost.total_auxiliaries
      for inputs in product((0, 1), repeat=fanin):
        expected = circuit.evaluate(inputs)[0]
        for output in (0, 1):
          minimum = min(
            qubo.energy(inputs + (output,) + auxiliaries)
            for auxiliaries in product(
              (0, 1), repeat=qubo.auxiliary_variables
            )
          )
          assert (minimum == 0) == (output == expected)
          assert minimum >= 0
