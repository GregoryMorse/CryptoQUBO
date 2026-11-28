from itertools import product

from compiler.atom_qubo import (
  evaluate_qubo,
  lifted_local_facet_catalog,
  verify_atom_qubo_encoding,
)
from compiler.lazy_atom_qubo import (
  compact_atom_from_global,
  compact_lifted_local_facet_catalog,
  standard_qubo_to_atom_order,
  synthesize_lazy_atom_qubo,
)


def test_compact_local_catalog_matches_eager_catalog():
  eager = lifted_local_facet_catalog(4, 4)
  compact = compact_lifted_local_facet_catalog(4, 4)
  assert len(eager) == len(compact)
  assert {atom.coefficients for atom in eager} == {
    atom.lift_coefficients() for atom in compact
  }
  for atom in compact:
    for row in product((0, 1), repeat=4):
      assert atom.energy(row) == evaluate_qubo(atom.lift_coefficients(), row)


def test_lazy_engine_constructs_every_ternary_predicate_at_width_zero_or_one():
  counts = {0: 0, 1: 0}
  for mask in range(256):
    table = tuple(bool(mask & (1 << row)) for row in range(8))
    result = synthesize_lazy_atom_qubo(
      table, 3, 0, coverage_batch_size=32
    )
    if result.status == "sat":
      width = 0
    else:
      assert result.status == "catalog-unsat"
      assert result.catalog_complete
      result = synthesize_lazy_atom_qubo(
        table, 3, 1, coverage_batch_size=32
      )
      width = 1
    assert result.status == "sat", mask
    assert verify_atom_qubo_encoding(table, result)[0]
    counts[width] += 1
  assert counts == {0: 226, 1: 30}


def test_lazy_engine_constructs_representative_six_bit_ranges():
  for lower, upper, width in ((5, 10, 2), (1, 62, 3), (0, 62, 2)):
    table = tuple(lower <= value <= upper for value in range(64))
    result = synthesize_lazy_atom_qubo(
      table,
      6,
      width,
      coverage_batch_size=128,
      maximum_iterations=100,
    )
    assert result.status == "sat", (lower, upper, result.message)
    assert verify_atom_qubo_encoding(table, result)[0]


def test_certified_global_atom_recovers_its_auxiliary_function():
  parity_atom = compact_atom_from_global(
    (1, -1, 3, -1, 0, -2, 2, 4, -2, -4, 4),
    source="checked-parity-potential",
  )
  result = synthesize_lazy_atom_qubo(
    lambda x, y, z: bool(x ^ y ^ z),
    3,
    1,
    max_local_arity=0,
    max_consecutive_product_support=0,
    extra_atoms=(parity_atom,),
    maximum_iterations=10,
  )
  assert result.status == "sat"
  assert result.selected_atom_sources == ("checked-parity-potential",)
  assert verify_atom_qubo_encoding(
    lambda x, y, z: bool(x ^ y ^ z), result
  )[0]


def test_legacy_coefficient_adapter():
  legacy = (-1, 3, -1, -2, 2, -2, 4, -4, 4, 0, 1)
  assert standard_qubo_to_atom_order(legacy, 3, 1) == (
    1, -1, 3, -1, 0, -2, 2, 4, -2, -4, 4
  )
