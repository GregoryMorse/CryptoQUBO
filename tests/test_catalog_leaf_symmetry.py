from scripts.analyze_catalog_leaf_symmetry import (
  audit,
  permutation_residual,
  split_zero_auxiliary_qubo,
)
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE


def test_permutation_residual_detects_and_accepts_swap_symmetry():
  # E = x0 + x1 - 2 x0 x1 is invariant under swapping its coordinates.
  linear, pairs, constant = split_zero_auxiliary_qubo(
    (1, 1, -2, 0), 2
  )
  assert constant == 0
  assert permutation_residual(linear, pairs, (1, 0)) == 0

  linear, pairs, _constant = split_zero_auxiliary_qubo(
    (1, 2, -2, 0), 2
  )
  assert permutation_residual(linear, pairs, (1, 0)) == 1


def test_complete_odd_catalog_leaves_share_global_complement_symmetry():
  result = audit(DEFAULT_MODULAR_CACHE, minimum_modulus=37)
  assert result["all_odd_moduli_complement_invariant"]
  assert {
    record["modulus"] for record in result["records"]
    if record["modulus"] % 2
  } >= {37, 41, 43, 47, 49, 53, 59, 61, 67, 71, 73, 79, 81}
