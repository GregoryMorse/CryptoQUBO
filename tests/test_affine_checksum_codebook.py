from scripts.search_affine_checksum_codebook import (
  modular_product_semantics,
  operand_checksum_reachability_batch,
  search_checksum,
  search_checksum_factorized_dp,
  search_checksum_vectorized,
)
from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem
from scripts.check_p31_circuit_checksum_compatibility import (
  exact_nonzero_null_vector,
)


def test_common_affine_checksum_selects_one_row_per_group():
  groups = {
    (0, 0): ((0, 0), (1, 0)),
    (1, 1): ((0, 1), (1, 1)),
  }
  candidate, representatives, _best = search_checksum(
    groups, width=2, primes=(3,), trials=100, seed=7
  )
  assert candidate is not None
  assert set(representatives) == set(groups)
  for row in representatives.values():
    assert sum(
      coefficient * bit
      for coefficient, bit in zip(candidate["coefficients"], row)
    ) % candidate["prime"] == candidate["constant"]


def test_missing_common_residue_reports_best_coverage_only():
  groups = {
    (0, 0): ((0,),),
    (1, 1): ((1,),),
  }
  candidate, representatives, best = search_checksum(
    groups, width=1, primes=(3,), trials=10, seed=1
  )
  assert candidate is None
  assert representatives is None
  assert best["covered_groups"] == 1


def test_vectorized_search_returns_the_same_kind_of_certificate():
  groups = {
    (0, 0): ((0, 0), (1, 0)),
    (1, 1): ((0, 1), (1, 1)),
  }
  candidate, representatives, _best = search_checksum_vectorized(
    groups, width=2, primes=(3,), trials=100, seed=7, batch_size=16
  )
  assert candidate is not None
  assert set(representatives) == set(groups)


def test_modular_product_semantics_matches_enumeration_for_composite_target():
  expected = tuple(
    (left, right)
    for left in range(9) for right in range(9)
    if left * right % 9 == 3
  )
  assert set(modular_product_semantics(9, 3)) == set(expected)


def test_operand_checksum_dp_matches_word_enumeration():
  import itertools
  import numpy as np

  basis = (1, 2, 3)
  coefficients = np.asarray(((1, 2, 1), (2, 1, 2)))
  reachable = operand_checksum_reachability_batch(
    basis, coefficients, modulus=7, checksum_modulus=3
  )
  expected = np.zeros_like(reachable)
  for trial, trial_coefficients in enumerate(coefficients):
    for word in itertools.product((0, 1), repeat=len(basis)):
      expected[
        trial,
        sum(weight * bit for weight, bit in zip(basis, word)) % 7,
        sum(value * bit for value, bit in zip(trial_coefficients, word)) % 3,
      ] = True
  assert np.array_equal(reachable, expected)


def test_factorized_dp_emits_valid_checksum_witnesses():
  problem = ExistentialModularMultiplicationProblem(
    7, 1, (1, 2, 3), (1, 2, 3)
  )
  candidate, representatives, _best = search_checksum_factorized_dp(
    problem, primes=(3,), trials=100, seed=7, batch_size=16
  )
  assert candidate is not None
  assert len(representatives) == 6
  for semantic, row in representatives.items():
    assert problem.is_valid(row)
    assert sum(
      coefficient * bit
      for coefficient, bit in zip(candidate["coefficients"], row)
    ) % candidate["prime"] == candidate["constant"]


def test_exact_nonzero_checksum_nullspace_dp():
  import numpy as np

  vector = exact_nonzero_null_vector(np.asarray(((1, -1),)), 3)
  assert vector is not None
  assert all(vector)
  assert (vector[0] - vector[1]) % 3 == 0
  assert exact_nonzero_null_vector(np.asarray(((1,),)), 3) is None
