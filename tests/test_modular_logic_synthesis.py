from compiler.modular_logic_synthesis import (
  evaluate_two_level_outputs,
  compile_disjoint_relation_dnf,
  positive_monomial_auxiliaries,
  synthesize_modular_two_level,
  synthesize_modular_xag_exact,
  synthesize_radix_witness_two_level,
)


def test_positive_monomial_auxiliary_counts():
  assert [
    positive_monomial_auxiliaries(width) for width in range(1, 13)
  ] == [0, 0, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3]


def test_prime_inverse_two_level_circuit_is_exact():
  result = synthesize_modular_two_level(
    7, relation="fixed_product", target=1
  )
  assert result.input_bits == 3
  for value in range(1, 7):
    assert evaluate_two_level_outputs(result, value) == pow(value, -1, 7)


def test_modular_square_two_level_circuit_is_exact():
  result = synthesize_modular_two_level(11, relation="square")
  assert result.input_bits == 4
  for value in range(11):
    assert evaluate_two_level_outputs(result, value) == value * value % 11


def test_exact_mod7_inverse_xag_compiles_to_small_qubo():
  result = synthesize_modular_xag_exact(
    7, relation="fixed_product", target=1
  )
  assert result.and_gates == 0
  assert result.circuit_auxiliary_variables == 0
  assert result.total_auxiliary_upper_bound == 2


def test_radix_witness_circuit_is_exact_on_its_selected_codebook():
  result = synthesize_radix_witness_two_level(
    7,
    (1, 2, 3),
    (1, 2, 3),
    relation="fixed_product",
    target=1,
  )
  right_basis = (1, 2, 3)
  for left_pattern in result.valid_inputs:
    left_residue = sum(
      weight for bit, weight in enumerate((1, 2, 3))
      if left_pattern & (1 << bit)
    ) % 7
    right_pattern = evaluate_two_level_outputs(result, left_pattern)
    right_residue = sum(
      weight for bit, weight in enumerate(right_basis)
      if right_pattern & (1 << bit)
    ) % 7
    assert left_residue * right_residue % 7 == 1


def test_disjoint_dnf_compiles_prime_inverse_relation_exactly():
  modulus = 7
  bits = 3
  rows = tuple(
    x | (pow(x, -1, modulus) << bits)
    for x in range(1, modulus)
  )
  encoding = compile_disjoint_relation_dnf(rows, 2 * bits)
  assert encoding.auxiliary_variables == modulus - 1
  for semantic in range(1 << (2 * bits)):
    minimum = min(
      encoding.energy(semantic, label)
      for label in range(1 << encoding.auxiliary_variables)
    )
    assert minimum == int(semantic not in rows)
