from itertools import product

from compiler.atom_qubo import evaluate_qubo, verify_atom_qubo_encoding
from compiler.lazy_atom_qubo import (
  compact_atom_from_global,
  synthesize_lazy_atom_qubo,
)
from compiler.potential_qubo import (
  BlockRelationLayout,
  assemble_transition_potential_qubo,
  discover_block_transition_system,
  synthesize_transition_potential,
  verify_transition_potential,
)


def multiplication_relation(first_bits, second_bits):
  product_bits = first_bits + second_bits

  def relation(*values):
    first = sum(
      int(bit) << shift
      for bit, shift in zip(values[:first_bits], reversed(range(first_bits)))
    )
    second = sum(
      int(bit) << shift
      for bit, shift in zip(
        values[first_bits:first_bits + second_bits],
        reversed(range(second_bits)),
      )
    )
    output = sum(
      int(bit) << shift
      for bit, shift in zip(values[first_bits + second_bits:],
                            reversed(range(product_bits)))
    )
    return first * second == output

  return relation


def two_by_k_layout(second_bits):
  # Semantic order is A[msb..lsb], B[msb..lsb], Y[msb..lsb].  Blocks are
  # consumed least-significant first.  The two high output bits are the final
  # carry in least-significant-first state order.
  input_count = 2 * (second_bits + 2)
  output_start = 2 + second_bits
  return BlockRelationLayout(
    input_count=input_count,
    parameter_indices=(0, 1),
    blocks=tuple(
      ((1 + second_bits - column,), (input_count - 1 - column,))
      for column in range(second_bits)
    ),
    terminal_state_indices=(output_start + 1, output_start),
    state_bits=2,
  )


def test_discovers_two_by_three_carry_states_from_relation_only():
  relation = multiplication_relation(2, 3)
  system = discover_block_transition_system(relation, two_by_k_layout(3))
  assert system.boundary_states == ((0,), (0, 1), (0, 1, 2), (0, 1, 2))
  assert tuple(len(states) for states in system.accepting_states) == (1, 1, 2, 3)
  assert len(system.transitions) == 14
  assert all(
    parameter * symbol_in[0] + state_in
    == symbol_out[0] + 2 * state_out
    for parameter, state_in, symbol_in, symbol_out, state_out
    in system.transitions
  )
  assert {
    (parameter, state, bit)
    for parameter, state, (bit,), _, _ in system.transitions
  } == {
    (parameter, state, bit)
    for parameter, states in enumerate(system.accepting_states)
    for state in states
    for bit in (0, 1)
  }


def test_discovers_and_assembles_two_by_three_telescoping_potential():
  relation = multiplication_relation(2, 3)
  system = discover_block_transition_system(relation, two_by_k_layout(3))
  certificate = synthesize_transition_potential(system, time_limit=30)
  assert certificate.status == "sat", certificate.message
  assert verify_transition_potential(certificate)[0]

  assembled = assemble_transition_potential_qubo(certificate)
  assert assembled.input_count == 10
  assert assembled.auxiliary_count == 3
  assert assembled.boundary_coordinates == (
    (None, None),
    (10, None),
    (11, 12),
    (6, 5),
  )
  for original in product((0, 1), repeat=10):
    energies = tuple(
      evaluate_qubo(assembled.coefficients, original + auxiliary)
      for auxiliary in product((0, 1), repeat=3)
    )
    assert min(energies) >= 0
    assert (min(energies) == 0) == relation(*original)

  # The final SAT layer receives only the discovered potential coefficients;
  # it must recover the three carry functions rather than being handed them.
  atom = compact_atom_from_global(
    assembled.coefficients, source="automatically-discovered-potential"
  )
  result = synthesize_lazy_atom_qubo(
    relation,
    10,
    3,
    max_local_arity=0,
    max_consecutive_product_support=0,
    extra_atoms=(atom,),
    maximum_iterations=20,
    time_limit=10,
  )
  assert result.status == "sat", result.message
  assert result.selected_atom_sources == ("automatically-discovered-potential",)
  assert verify_atom_qubo_encoding(relation, result)[0]


def test_discovered_tile_transfers_from_two_by_three_to_two_by_four():
  source_relation = multiplication_relation(2, 3)
  source = discover_block_transition_system(source_relation, two_by_k_layout(3))
  certificate = synthesize_transition_potential(source, time_limit=30)
  assert certificate.status == "sat", certificate.message

  target_relation = multiplication_relation(2, 4)
  target = discover_block_transition_system(target_relation, two_by_k_layout(4))
  # Stationarity is a measured property, not an arithmetic assumption.
  assert target.transitions == source.transitions
  assert target.accepting_states == source.accepting_states
  transferred = type(certificate)(
    target,
    certificate.tile_coefficients,
    certificate.potentials,
    certificate.status,
    certificate.iterations,
    certificate.path_cuts,
    certificate.elapsed,
    "transferred to a longer recognized block relation",
  )
  assert verify_transition_potential(transferred)[0]
  assembled = assemble_transition_potential_qubo(transferred)
  assert assembled.auxiliary_count == 5
  # Full lifted verification is 2**17 rows.
  for original in product((0, 1), repeat=12):
    energies = tuple(
      evaluate_qubo(assembled.coefficients, original + auxiliary)
      for auxiliary in product((0, 1), repeat=5)
    )
    assert min(energies) >= 0
    assert (min(energies) == 0) == target_relation(*original)
