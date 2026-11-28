from __future__ import annotations

import json
from pathlib import Path

from scripts.compose_crt_modular_leaves import (
  catalog_target_one_entries,
  compose_crt_leaf,
  prime_power_factors,
)
from sat_qubo.modular_cache import (
  compose_crt_cache_entry,
  is_prime_power_modulus,
  load_modular_cache,
)
from sat_qubo.factoring_qubo import get_qubo_ilp_mul_mod_n_eq_k
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  ExistentialModularSquareProblem,
  verify_existential_modular_multiplication_qubo,
)


ROOT = Path(__file__).resolve().parents[1]
CATALOG = ROOT / "sat_qubo/data/qubo_mod_n_eq_k.json"


def test_prime_power_factorization() -> None:
  assert prime_power_factors(51) == (3, 17)
  assert prime_power_factors(60) == (4, 3, 5)
  assert prime_power_factors(128) == (128,)
  assert is_prime_power_modulus(128)
  assert not is_prime_power_modulus(15)


def test_core_composer_rebuilds_every_modulus_15_relation() -> None:
  complete = load_modular_cache(CATALOG)
  assert all(is_prime_power_modulus(key[0]) for key in complete)
  atomic = {
    key: entry for key, entry in complete.items()
    if is_prime_power_modulus(key[0])
  }
  for target in (0, 1, 3, 5):
    entry = compose_crt_cache_entry(atomic, 15, target=target)
    problem = ExistentialModularMultiplicationProblem(
      15, target, entry[2], entry[3], _coverage_proved=True,
    )
    verified, message, _witnesses = (
      verify_existential_modular_multiplication_qubo(
        problem, entry[6], 0,
      )
    )
    assert verified, message

  square = compose_crt_cache_entry(atomic, 15, square=True)
  square_problem = ExistentialModularSquareProblem(
    15, square[2], square[4],
  )
  verified, message, _witnesses = (
    verify_existential_modular_multiplication_qubo(
      square_problem, square[6], 0,
    )
  )
  assert verified, message


def test_public_lookup_derives_composites_without_catalog_rows() -> None:
  for target in (0, 1, 3, 5, 7):
    entry = get_qubo_ilp_mul_mod_n_eq_k(15, target, square=False)
    problem = ExistentialModularMultiplicationProblem(
      15, target, entry[2], entry[3], _coverage_proved=True,
    )
    verified, message, _witnesses = (
      verify_existential_modular_multiplication_qubo(
        problem, entry[6], len(entry[7]),
      )
    )
    assert verified, message
  square = get_qubo_ilp_mul_mod_n_eq_k(15, None, square=True)
  problem = ExistentialModularSquareProblem(15, square[2], square[4])
  verified, message, _witnesses = (
    verify_existential_modular_multiplication_qubo(
      problem, square[6], len(square[7]),
    )
  )
  assert verified, message


def test_compose_modulus_15_is_exact() -> None:
  entries = catalog_target_one_entries(CATALOG)
  result = compose_crt_leaf(15, [entries[3], entries[5]])
  assert result["verified"] is True
  assert result["total_variables"] == 10
  assert result["auxiliary_bits"] == 0


def test_compose_modulus_51_is_exact() -> None:
  entries = catalog_target_one_entries(CATALOG)
  result = compose_crt_leaf(51, [entries[3], entries[17]])
  assert result["verified"] is True
  assert result["total_variables"] == 14
  assert len(result["left_basis"]) == len(result["right_basis"]) == 7
  # The only coefficient above two is the physically irrelevant sum of the
  # two source constants.
  assert result["max_abs_coefficient"] == 3
  assert result["max_abs_physical_coefficient"] == 2
