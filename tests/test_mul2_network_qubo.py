from compiler.mul2_network_qubo import (
  EmbeddedMul2Atom,
  compile_mul_gf2_4_mul2_network_qubo,
  known_mul_gf2_4_mul2_network,
  score_mul_gf2_4_mul2_network,
  verify_mul_gf2_4_mul2_network,
  verify_mul_gf2_4_mul2_network_qubo,
)


def _verify_compiled(atoms, expected_auxiliaries):
  verified, message = verify_mul_gf2_4_mul2_network(atoms)
  assert verified, message
  encoding = compile_mul_gf2_4_mul2_network_qubo(atoms)
  assert encoding.auxiliary_count == expected_auxiliaries
  assert encoding.output_bases_checked == 840
  verified, message = verify_mul_gf2_4_mul2_network_qubo(encoding)
  assert verified, message
  return encoding


def test_known_three_atom_network_compiles_to_twenty():
  atoms = known_mul_gf2_4_mul2_network()
  cost = score_mul_gf2_4_mul2_network(atoms)
  assert (
    cost.atom_columns,
    cost.input_quotient_columns,
    cost.output_quotient_columns,
    cost.auxiliary_count,
  ) == (12, 4, 4, 20)
  _verify_compiled(atoms, 20)


def test_sat_discovered_network_needs_output_basis_optimization():
  atoms = (
    EmbeddedMul2Atom((4, 8), (4, 8), (14, 7)),
    EmbeddedMul2Atom((14, 7), (9, 14), (5, 10)),
    EmbeddedMul2Atom((1, 2), (1, 2), (4, 8)),
  )
  assert score_mul_gf2_4_mul2_network(atoms).auxiliary_count == 21
  _verify_compiled(atoms, 20)
