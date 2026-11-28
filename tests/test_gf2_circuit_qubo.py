from compiler.gf2_circuit_qubo import (
  aes_sbox_eliminated_xor_qubo,
  aes_sbox_permutation,
  mul_gf2_4_composed_qubo,
  modinv_gf2_8_eliminated_xor_qubo,
  verify_aes_sbox_eliminated_xor_qubo,
  verify_modinv_gf2_8_eliminated_xor_qubo,
)


def test_mul_gf2_4_composed_qubo_has_twenty_auxiliaries():
  encoding = mul_gf2_4_composed_qubo()
  assert encoding.variable_count == 32
  assert encoding.auxiliary_count == 20
  assert len(encoding.xor_operations) == 4
  assert len(encoding.mul2_operations) == 3
  assert len(encoding.output_operations) == 4
  assert len(encoding.coefficient_vector()) == 529
  assert 2 * encoding.range_penalty_weight > encoding.atom_absolute_bound
  for value in range(256):
    inputs = tuple(
      (value >> shift) & 1 for shift in reversed(range(8))
    )
    witness = encoding.satisfying_assignment(inputs)
    assert encoding.energy(witness) == 0


def test_modinv_gf2_8_eliminated_xor_qubo():
  encoding = modinv_gf2_8_eliminated_xor_qubo()
  assert encoding.variable_count == 79
  assert encoding.auxiliary_count == 63
  assert len(encoding.xor_operations) == 10
  assert len(encoding.mul2_operations) == 9
  assert len(encoding.output_operations) == 8
  assert 2 * encoding.range_penalty_weight > encoding.atom_absolute_bound
  verified, message = verify_modinv_gf2_8_eliminated_xor_qubo(encoding)
  assert verified, message


def test_modinv_gf2_8_eliminated_xor_witnesses_are_zero():
  encoding = modinv_gf2_8_eliminated_xor_qubo()
  for integer in (0, 1, 2, 3, 0x53, 0xCA, 0xFE, 0xFF):
    inputs = tuple(
      (integer >> shift) & 1 for shift in reversed(range(8))
    )
    witness = encoding.satisfying_assignment(inputs)
    assert set(witness) == set(
      encoding.semantic_variables + encoding.auxiliary_variables
    )
    assert encoding.energy(witness) == 0


def test_aes_sbox_frobenius_reduction_is_exact():
  permutation = aes_sbox_permutation()
  assert permutation[0x00] == 0x63
  assert permutation[0x53] == 0xED
  assert permutation[0x7C] == 0x10
  encoding = aes_sbox_eliminated_xor_qubo()
  assert encoding.variable_count == 101
  assert encoding.auxiliary_count == 85
  assert len(encoding.mul2_operations) == 9
  assert len(encoding.output_operations) == 0
  assert len(encoding.basis_output_operations) == 8
  assert sum(
    len(operation.quotient_variables)
    for operation in encoding.basis_output_operations
  ) == 16
  verified, message = verify_aes_sbox_eliminated_xor_qubo(encoding)
  assert verified, message
