from __future__ import annotations

import itertools
import random

from sat_qubo.modular_qubo import (
  compile_full_rank_power_two_quotient,
  solve_composite_modular_linear_system,
  solve_power_of_two_modular_linear_system,
)


def _brute(matrix, rhs, modulus):
  width = len(matrix[0])
  for candidate in itertools.product(range(modulus), repeat=width):
    if all(
      sum(value * weight for value, weight in zip(row, candidate)) % modulus
      == target % modulus
      for row, target in zip(matrix, rhs)
    ):
      return candidate
  return None


def test_nonunit_pivot_divisibility() -> None:
  assert solve_composite_modular_linear_system(((2,),), (1,), 4) is None
  solution = solve_composite_modular_linear_system(((2,),), (2,), 4)
  assert solution is not None
  assert 2 * solution.particular[0] % 4 == 2


def test_random_small_systems_match_exhaustive_search() -> None:
  random.seed(20260817)
  for modulus in (4, 6, 8):
    for _ in range(20):
      rows, width = 3, 2
      matrix = tuple(
        tuple(random.randrange(modulus) for _ in range(width))
        for _ in range(rows)
      )
      rhs = tuple(random.randrange(modulus) for _ in range(rows))
      expected = _brute(matrix, rhs, modulus)
      actual = solve_composite_modular_linear_system(matrix, rhs, modulus)
      assert (actual is None) == (expected is None)
      if actual is not None:
        assert all(
          sum(value * weight for value, weight in zip(row, actual.particular)) % modulus
          == target
          for row, target in zip(matrix, rhs)
        )


def test_fast_power_two_solver_matches_exhaustive_search() -> None:
  random.seed(20260818)
  for modulus in (2, 4, 8, 16):
    for _ in range(60):
      rows, width = 4, 3
      matrix = tuple(
        tuple(random.randrange(modulus) for _ in range(width))
        for _ in range(rows)
      )
      rhs = tuple(random.randrange(modulus) for _ in range(rows))
      expected = _brute(matrix, rhs, modulus)
      actual = solve_power_of_two_modular_linear_system(matrix, rhs, modulus)
      assert (actual is None) == (expected is None)
      if actual is not None:
        assert all(
          sum(value * weight for value, weight in zip(row, actual.particular)) % modulus
          == target
          for row, target in zip(matrix, rhs)
        )


def test_compiled_full_rank_quotient_matches_exact_solver() -> None:
  random.seed(20260819)
  for modulus in (4, 8, 16):
    for _ in range(20):
      # The identity prefix guarantees full column rank modulo two while the
      # remaining rows exercise nontrivial quotient syndromes.
      width = 3
      matrix = tuple(
        tuple(int(row == column) for column in range(width))
        for row in range(width)
      ) + tuple(
        tuple(random.randrange(modulus) for _ in range(width))
        for _ in range(4)
      )
      quotient = compile_full_rank_power_two_quotient(matrix, modulus)
      for _ in range(20):
        rhs = tuple(random.randrange(modulus) for _ in matrix)
        expected = solve_power_of_two_modular_linear_system(
          matrix, rhs, modulus,
        )
        assert quotient.contains(rhs) == (expected is not None)
        syndrome = quotient.syndrome(rhs)
        bits = quotient.represented_bits(rhs)
        for reduced_bits in range(modulus.bit_length()):
          reduced_modulus = 1 << reduced_bits
          represented = all(value % reduced_modulus == 0
                            for value in syndrome)
          if reduced_bits:
            exact = solve_power_of_two_modular_linear_system(
              matrix, rhs, reduced_modulus,
            ) is not None
            assert represented == exact
        assert bits == min(
          modulus.bit_length() - 1,
          min(((value & -value).bit_length() - 1
               for value in syndrome if value), default=99),
        )


def test_compiled_quotient_signature_is_additive() -> None:
  modulus = 16
  matrix = (
    (1, 0), (0, 1), (1, 1), (3, 5), (8, 2),
  )
  quotient = compile_full_rank_power_two_quotient(matrix, modulus)
  first = (2, 4, 7, 9, 1)
  second = (5, 3, 6, 2, 8)
  combined = tuple((a + b) % modulus for a, b in zip(first, second))
  assert quotient.syndrome(combined) == tuple(
    (a + b) % modulus
    for a, b in zip(quotient.syndrome(first), quotient.syndrome(second))
  )


def test_compiled_quotient_rejects_rank_deficiency() -> None:
  try:
    compile_full_rank_power_two_quotient(((1, 1), (0, 0)), 8)
  except ValueError as error:
    assert "full column rank" in str(error)
  else:
    raise AssertionError("rank-deficient matrix was accepted")
