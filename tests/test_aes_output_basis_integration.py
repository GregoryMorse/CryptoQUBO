import itertools
from unittest.mock import patch

import logic_crypto  # noqa: F401 - wires the legacy QUBO modules together
from compiler.gf2_circuit_qubo import aes_sbox_permutation
from sat_qubo.aes_qubo import aes_s_box_output_basis
from sat_qubo.cnf_tools import (
  AFFINEOUTPUTBASIS,
  MULTIXNOR,
  MULTIXOR,
  bits_to_integer,
  integer_to_bits,
  var_to_bits,
  wff_outputs_to_cnf_unconstrained,
)
from sat_qubo.ksat_qubo import expand_affine_output_bases
from sat_qubo.ksat_qubo import max_ksat_to_qubo
from sat_qubo.xor_basis import direct_xor_auxiliaries


def test_tagged_sbox_matches_every_standard_aes_entry():
  actual = tuple(
    bits_to_integer(aes_s_box_output_basis(integer_to_bits(value, 8)))
    for value in range(256)
  )
  assert actual == aes_sbox_permutation()


def test_tagged_sbox_output_basis_needs_thirteen_quotient_bits():
  outputs = aes_s_box_output_basis(var_to_bits("x", 8))
  _cnf, _varmap, submap, _formmaps, _results = (
    wff_outputs_to_cnf_unconstrained(outputs)
  )
  tagged = [
    relation
    for relation in submap
    if len(relation[1]) == 2
    and relation[1][0] == AFFINEOUTPUTBASIS
  ]
  assert len(tagged) == 1
  rows = expand_affine_output_bases(tagged)
  assert len(rows) == 8
  assert sum(
    direct_xor_auxiliaries(len(relation[1][1][1]) + 1)
    for relation in rows
  ) == 13


def test_internal_affine_outputs_are_projected_exactly():
  specification = (
    (0b01, 0b10),
    (0, 0),
    ((0b11, 0), (0b10, 1)),
  )
  relations = [
    (
      ("y0", "y1"),
      (AFFINEOUTPUTBASIS, (specification, ("x0", "x1"))),
    ),
    (("z0",), (MULTIXOR, ((), ("y0", "a")))),
    (("z1",), (MULTIXNOR, ((), ("y1", "b")))),
  ]
  projected = expand_affine_output_bases(relations)
  assert all(
    variable not in {"y0", "y1"}
    for outputs, relation in projected
    for variable in outputs + relation[1][1]
  )

  def satisfies(rows, values):
    for outputs, relation in rows:
      support = outputs + relation[1][1]
      parity = sum(values[variable] for variable in support) & 1
      if parity != (relation[0] == MULTIXNOR):
        return False
    return True

  for bits in itertools.product((0, 1), repeat=6):
    values = dict(zip(("x0", "x1", "a", "b", "z0", "z1"), bits))
    values["y0"] = values["x0"]
    values["y1"] = values["x1"]
    assert satisfies(projected, values) == satisfies(relations[1:], values)


def test_max_ksat_can_skip_the_legacy_xor_fixed_point():
  relations = [
    (("y0",), (MULTIXOR, ((), ("x0", "x1")))),
    (("y1",), (MULTIXOR, ((), ("x1", "x2")))),
  ]
  with patch(
    "sat_qubo.aes_qubo._simplify_xor_system_pass",
    side_effect=AssertionError("legacy fixed-point pass should be skipped"),
  ):
    bqm, _const, _varmap, _submap = max_ksat_to_qubo(
      set(),
      {},
      qubomaps=relations,
      xor_iterations=0,
      xor_fixed_point=False,
    )
  assert bqm
