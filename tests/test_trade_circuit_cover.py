from compiler.multiplication_qubo import make_rectangular_multiplication_relation
from compiler.trade_circuit_cover import (
  find_trade_circuit_cover,
  generate_small_circuit_columns,
  verify_trade_circuit_cover,
)
from sat_qubo.binary_square import binary_square_relation_table


def _mul3_operand_row(semantic_row: int) -> int:
  return ((semantic_row >> 9) & 7) | (((semantic_row >> 6) & 7) << 3)


def test_small_circuit_columns_are_canonical_and_unique():
  columns = generate_small_circuit_columns(3)
  mask = (1 << (1 << 3)) - 1
  assert columns
  assert len({candidate.column for candidate in columns}) == len(columns)
  assert all(candidate.column <= (mask ^ candidate.column) for candidate in columns)


def test_mul3_has_a_four_signal_trade_circuit_cover():
  result = find_trade_circuit_cover(
    make_rectangular_multiplication_relation(3, 3),
    12,
    6,
    _mul3_operand_row,
    candidates=generate_small_circuit_columns(
      6,
      symmetric_scopes=((0, 1, 2), (3, 4, 5), tuple(range(6))),
    ),
  )
  assert result.status == "sat"
  assert len(result.hyperedges) == 130
  assert len(result.selected) == 4
  assert verify_trade_circuit_cover(result) == (
    True,
    "every coefficient-free trade is broken",
  )


def test_square6_has_a_three_signal_trade_circuit_cover():
  result = find_trade_circuit_cover(
    binary_square_relation_table(6),
    18,
    6,
    lambda semantic_row: (semantic_row >> 12) & 63,
  )
  assert result.status == "sat"
  assert len(result.hyperedges) == 31
  assert len(result.selected) == 3
  assert verify_trade_circuit_cover(result) == (
    True,
    "every coefficient-free trade is broken",
  )
