from compiler.gaussian_qubo import (
  synthesize_gaussian_facet_qubo,
  verify_gaussian_facet_qubo,
)


def test_gaussian_facet_recovers_pair_nand_without_coefficients():
  result = synthesize_gaussian_facet_qubo(
    lambda x, y, z: not (x and y),
    input_count=3,
    maximum_iterations=100,
  )
  assert result.status == "sat"
  assert result.rank == 6
  assert verify_gaussian_facet_qubo(
    lambda x, y, z: not (x and y), result
  )[0]


def test_gaussian_facet_reports_only_ansatz_unsat_for_small_zero_face():
  result = synthesize_gaussian_facet_qubo(
    lambda x, y, z: not (x and y and z),
    input_count=3,
  )
  assert result.status == "ansatz-unsat"
  assert "too few" not in result.message


def test_gaussian_facet_handles_constant_relations():
  empty = synthesize_gaussian_facet_qubo(
    [False, False, False, False], input_count=2
  )
  full = synthesize_gaussian_facet_qubo(
    [True, True, True, True], input_count=2
  )
  assert empty.status == full.status == "sat"
  assert empty.coefficients == (1, 0, 0, 0)
  assert full.coefficients == (0, 0, 0, 0)
