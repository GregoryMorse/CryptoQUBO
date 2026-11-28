from compiler.zero_auxiliary_relation_qubo import (
  synthesize_zero_auxiliary_relation_qubo,
)


def test_exposed_full_adder_is_zero_auxiliary_at_minimum_maxq_four():
  words = tuple(row.bit_count() for row in range(8))
  result = synthesize_zero_auxiliary_relation_qubo(3, 2, words)
  assert result.status == "sat"
  assert result.maximum_absolute_coefficient == 4
  assert result.verify()
  bounded = synthesize_zero_auxiliary_relation_qubo(
    3, 2, words, coefficient_cap=3,
  )
  assert bounded.status == "unsat"


def test_exposed_duplicate_carry_makes_full_adder_maxq_two():
  words = tuple(
    (row.bit_count() & 1)
    | ((row.bit_count() >> 1) << 1)
    | ((row.bit_count() >> 1) << 2)
    for row in range(8)
  )
  result = synthesize_zero_auxiliary_relation_qubo(3, 3, words)
  assert result.status == "sat"
  assert result.maximum_absolute_coefficient == 2
  assert result.verify()


def test_exposed_duplicate_product_makes_and_maxq_two():
  value = tuple(int(bool((row & 1) and (row & 2))) for row in range(4))
  words = tuple(bit | (bit << 1) for bit in value)
  result = synthesize_zero_auxiliary_relation_qubo(2, 2, words)
  assert result.status == "sat"
  assert result.maximum_absolute_coefficient == 2
  assert result.verify()
