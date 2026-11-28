from itertools import product

import pytest

from compiler.diagonal_multiplication_qubo import (
  DiagonalMultiplicationTransition,
  diagonal_carry_trace,
  diagonal_multiplication_transition_tile,
  diagonal_multiplier_auxiliary_count,
  diagonal_multiplier_carry_bound,
  diagonal_multiplier_tile,
  diagonal_multiplier_witness,
  verified_diagonal_transition_local_lower_bound,
)
from compiler.product_sum_qubo import make_product_sum_relation


def test_diagonal_transition_uses_logarithmic_carry_width():
  assert [DiagonalMultiplicationTransition(m).carry_bits for m in range(1, 9)] == [
    0, 1, 2, 2, 3, 3, 3, 3
  ]


def test_diagonal_transition_matches_the_integer_balance():
  relation = DiagonalMultiplicationTransition(3)
  valid = 0
  for values in product((0, 1), repeat=relation.n):
    first, second, output, carry_in, carry_out = relation.split(values)
    expected = (
      carry_in < 3
      and carry_out < 3
      and carry_in + sum(a * b for a, b in zip(first, second))
      == output + 2 * carry_out
    )
    assert relation(*values) == expected
    valid += expected
  assert valid > 0


@pytest.mark.parametrize("first_bits,second_bits", [(2, 7), (3, 4), (4, 4)])
def test_diagonal_trace_reconstructs_every_product(first_bits, second_bits):
  bound = diagonal_multiplier_carry_bound(min(first_bits, second_bits))
  for first in range(1 << first_bits):
    for second in range(1 << second_bits):
      trace = diagonal_carry_trace(
        first_bits, second_bits, first, second
      )
      reconstructed = sum(output << column for column, (_, output, _) in enumerate(trace))
      assert reconstructed == first * second
      assert trace[0][0] == 0
      assert trace[-1][2] == 0
      assert all(carry_in < bound and carry_out < bound for carry_in, _, carry_out in trace)


@pytest.mark.parametrize("term_count", [1, 2, 3, 4])
def test_checked_diagonal_transition_certificates_project_exactly(term_count):
  tile = diagonal_multiplication_transition_tile(term_count)
  relation = DiagonalMultiplicationTransition(term_count)
  assert tile.local_auxiliaries == term_count - 1
  for semantic in product((0, 1), repeat=relation.n):
    energies = [
      tile.energy(semantic + auxiliary)
      for auxiliary in product((0, 1), repeat=tile.local_auxiliaries)
    ]
    assert min(energies) == 0 if relation(*semantic) else min(energies) > 0


def test_two_by_two_diagonal_composition_projects_exactly():
  tile = diagonal_multiplier_tile(2, 2)
  assert tile.local_auxiliaries == diagonal_multiplier_auxiliary_count(2, 2) == 7
  semantic_count = len(tile.input_names) + len(tile.output_names)
  for semantic in product((0, 1), repeat=semantic_count):
    energies = (
      tile.energy(semantic + auxiliary)
      for auxiliary in product((0, 1), repeat=tile.local_auxiliaries)
    )
    first = semantic[0] + 2 * semantic[1]
    second = semantic[2] + 2 * semantic[3]
    encoded_product = sum(semantic[4 + bit] << bit for bit in range(4))
    assert (min(energies) == 0) == (first * second == encoded_product)


@pytest.mark.parametrize(
  "first_bits,second_bits", [(2, 3), (3, 3), (3, 4), (4, 4)]
)
def test_diagonal_composition_has_zero_checked_witnesses(first_bits, second_bits):
  tile = diagonal_multiplier_tile(first_bits, second_bits)
  for first in range(1 << first_bits):
    for second in range(1 << second_bits):
      values = {
        **{f"a{bit}": (first >> bit) & 1 for bit in range(first_bits)},
        **{f"b{bit}": (second >> bit) & 1 for bit in range(second_bits)},
        **{
          f"p{bit}": (first * second >> bit) & 1
          for bit in range(first_bits + second_bits)
        },
        **diagonal_multiplier_witness(
          first_bits, second_bits, first, second
        ),
      }
      assert tile.energy(values) == 0


def test_four_product_sum_is_a_fixed_carry_diagonal_restriction():
  product_sum = make_product_sum_relation(4)
  diagonal = DiagonalMultiplicationTransition(4)
  for values in product((0, 1), repeat=11):
    pairs = values[:8]
    output = values[8:]
    first = pairs[0::2]
    second = pairs[1::2]
    diagonal_values = (
      *first,
      *second,
      output[2],
      0,
      0,
      output[0],
      output[1],
    )
    assert product_sum(*values) == diagonal(*diagonal_values)


def test_product_sum_trades_force_linear_local_width_through_six_terms():
  assert [
    verified_diagonal_transition_local_lower_bound(term_count)
    for term_count in (4, 5, 6)
  ] == [3, 4, 5]
