from compiler.generalized_gate_synthesis import (
  synthesize_generalized_gate_circuit,
  truth_columns_from_values,
)
from compiler.generalized_gate_maxsat import (
  synthesize_generalized_gate_circuit_maxsat,
)
from compiler.generalized_gate_chain_maxsat import (
  synthesize_generalized_gate_chain_maxsat,
)
from scripts.generate_qubo_mod_cache import (
  load_generalized_gate_chain_certificate,
)


def test_single_wide_or_and_xor_use_exact_log_costs():
  inputs = range(16)
  or_column = truth_columns_from_values(
    [int(value != 0) for value in inputs], 1
  )
  xor_column = truth_columns_from_values(
    [value.bit_count() & 1 for value in inputs], 1
  )
  wide_or = synthesize_generalized_gate_circuit(
    4, or_column, max_gates=1, max_fanin=4
  )
  wide_xor = synthesize_generalized_gate_circuit(
    4, xor_column, max_gates=1, max_fanin=4
  )
  assert wide_or.status == "sat"
  assert wide_or.circuit.cost.total_auxiliaries == 1
  assert wide_xor.status == "sat"
  assert wide_xor.circuit.cost.total_auxiliaries == 2
  for value in inputs:
    bits = tuple((value >> bit) & 1 for bit in range(4))
    assert wide_or.circuit.evaluate(bits) == (int(value != 0),)
    assert wide_xor.circuit.evaluate(bits) == (value.bit_count() & 1,)


def test_arbitrary_depth_search_reuses_a_semantic_output():
  values = []
  for value in range(16):
    a, b, c, d = tuple((value >> bit) & 1 for bit in range(4))
    shared = a & b & c & d
    values.append(shared | ((shared ^ a ^ b) << 1))
  result = synthesize_generalized_gate_circuit(
    4,
    truth_columns_from_values(values, 2),
    max_gates=2,
    max_fanin=4,
    beam_width=128,
  )
  assert result.status == "sat"
  assert result.circuit.cost.total_auxiliaries == 2
  for value, expected in enumerate(values):
    bits = tuple((value >> bit) & 1 for bit in range(4))
    actual = sum(
      bit << index for index, bit in enumerate(result.circuit.evaluate(bits))
    )
    assert actual == expected


def test_partial_function_care_rows_are_respected():
  # On rows 1..6 modulo seven, inversion is only a permutation of input bits.
  values = (0, 1, 4, 5, 2, 3, 6, 0)
  care = sum(1 << row for row in range(1, 7))
  result = synthesize_generalized_gate_circuit(
    3,
    truth_columns_from_values(values, 3),
    max_gates=1,
    care_mask=care,
  )
  assert result.status == "sat"
  assert result.circuit.cost.total_auxiliaries == 0
  for value in range(1, 7):
    bits = tuple((value >> bit) & 1 for bit in range(3))
    actual = sum(
      bit << index for index, bit in enumerate(result.circuit.evaluate(bits))
    )
    assert actual == values[value]


def test_auxiliary_budget_prunes_more_expensive_topologies():
  values = [value.bit_count() & 1 for value in range(16)]
  result = synthesize_generalized_gate_circuit(
    4,
    truth_columns_from_values(values, 1),
    max_gates=2,
    max_fanin=4,
    max_auxiliary_cost=1,
  )
  assert result.status == "unknown"


def test_weighted_maxsat_selects_a_shared_multilevel_dag():
  values = []
  for value in range(8):
    a, b, c = tuple((value >> bit) & 1 for bit in range(3))
    shared = a & b
    values.append(shared | ((shared ^ c) << 1))
  result = synthesize_generalized_gate_circuit_maxsat(
    3,
    truth_columns_from_values(values, 2),
    max_depth=2,
    max_fanin=3,
    source_pool_limit=16,
    signals_per_layer=64,
    generation_time_limit=10,
  )
  assert result.status == "sat"
  # y0 is itself the shared AND result, so its wire is a semantic output and
  # free; only the three-input XOR quotient remains.
  assert result.circuit.cost.total_auxiliaries == 1
  for value, expected in enumerate(values):
    inputs = tuple((value >> bit) & 1 for bit in range(3))
    actual = sum(
      bit << index for index, bit in enumerate(result.circuit.evaluate(inputs))
    )
    assert actual == expected


def test_weighted_maxsat_jointly_selects_allowed_output_codewords():
  guidance = tuple((value * value) & 3 for value in range(8))
  direct = tuple(value & 3 for value in range(8))
  allowed = tuple(
    tuple(sorted({guidance[row], direct[row]})) for row in range(8)
  )
  result = synthesize_generalized_gate_circuit_maxsat(
    3,
    truth_columns_from_values(guidance, 2),
    max_depth=2,
    max_fanin=3,
    source_pool_limit=16,
    signals_per_layer=64,
    generation_time_limit=10,
    allowed_output_patterns=allowed,
  )
  assert result.status == "sat"
  assert result.circuit.cost.total_auxiliaries == 0
  for value in range(8):
    inputs = tuple((value >> bit) & 1 for bit in range(3))
    actual = sum(
      bit << output
      for output, bit in enumerate(result.circuit.evaluate(inputs))
    )
    assert actual in allowed[value]


def test_direct_chain_maxsat_synthesizes_topology_and_output_alias():
  allowed = tuple(((value & 1) & ((value >> 1) & 1),) for value in range(4))
  result = synthesize_generalized_gate_chain_maxsat(
    2, 1, allowed, max_gates=1, max_auxiliary_cost=0
  )
  assert result.status == "sat"
  assert result.circuit.cost.total_auxiliaries == 0
  assert result.circuit.cost.and_or_gates == 1
  for value in range(4):
    inputs = tuple((value >> bit) & 1 for bit in range(2))
    assert result.circuit.evaluate(inputs) == allowed[value]


def test_direct_chain_maxsat_prices_a_three_input_xor_exactly():
  allowed = tuple(((value.bit_count() & 1),) for value in range(8))
  result = synthesize_generalized_gate_chain_maxsat(
    3, 1, allowed, max_gates=1, max_auxiliary_cost=1
  )
  assert result.status == "sat"
  assert result.circuit.cost.total_auxiliaries == 1
  assert result.circuit.cost.xor_xnor_gates == 1
  for value in range(8):
    inputs = tuple((value >> bit) & 1 for bit in range(3))
    assert result.circuit.evaluate(inputs) == allowed[value]


def test_direct_chain_reports_exact_budget_unsat():
  allowed = tuple(((value.bit_count() & 1),) for value in range(8))
  result = synthesize_generalized_gate_chain_maxsat(
    3, 1, allowed, max_gates=1, max_auxiliary_cost=0
  )
  assert result.status == "unsat"
  assert result.circuit is None
  assert "proved UNSAT" in result.message


def test_generalized_chain_certificate_recompiles_into_square_cache_entry():
  additions = load_generalized_gate_chain_certificate({
    "format": "cryptoqubo.generalized-gate-radix-chain",
    "status": "sat",
    "modulus": 2,
    "relation": "square",
    "target": None,
    "left_basis": [1],
    "right_basis": [1],
    "gates": [],
    "output_bindings": [{"wire": "x0", "inverted": False}],
  })
  entry = additions[(2, -1, True)]
  assert entry[0] == 1
  assert entry[4] == (1,)
  assert entry[7] == []
