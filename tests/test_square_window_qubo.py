from compiler.square_window_qubo import (
  make_square_window_relation,
  schoolbook_square_auxiliaries,
  square_split_carry_bits,
  square_window_candidate_columns,
)
from sat_qubo.binary_square import square_column_trace


def _row_index(bits):
  return sum(bit << (len(bits) - 1 - index) for index, bit in enumerate(bits))


def test_schoolbook_square_uses_distinct_cross_products():
  assert [schoolbook_square_auxiliaries(width) for width in range(1, 7)] == [
    0, 1, 3, 6, 10, 15
  ]


def test_two_windows_compose_to_the_complete_width_six_square():
  width = 6
  split = 4
  carry_bits = square_split_carry_bits(width, split)
  assert carry_bits == 1
  low = make_square_window_relation(
    width, 0, split, x_bits=3, carry_out_bits=carry_bits
  )
  high = make_square_window_relation(
    width,
    split,
    2 * width,
    carry_in_bits=carry_bits,
    reachable_carry_only=True,
  )
  for value in range(1 << width):
    trace = square_column_trace(value, width)
    carry = trace[split].carry_in
    square = value * value
    low_bits = (
      tuple((value >> bit) & 1 for bit in range(3))
      + tuple((square >> bit) & 1 for bit in range(split))
      + (carry,)
    )
    high_bits = (
      tuple((value >> bit) & 1 for bit in range(width))
      + (carry,)
      + tuple(
        (square >> bit) & 1 for bit in range(split, 2 * width)
      )
    )
    assert low.table[_row_index(low_bits)]
    assert high.table[_row_index(high_bits)]

    wrong_high = list(high_bits)
    wrong_high[width + carry_bits] ^= 1
    assert not high.table[_row_index(wrong_high)]


def test_unreachable_incoming_carry_is_a_safe_high_window_dont_care():
  relation = make_square_window_relation(
    6, 4, 12, carry_in_bits=1, reachable_carry_only=True
  )
  value = 0
  wrong_carry = 1
  for output in (0, 1, 17, 255):
    bits = (
      tuple((value >> bit) & 1 for bit in range(6))
      + (wrong_carry,)
      + tuple((output >> bit) & 1 for bit in range(8))
    )
    assert relation.table[_row_index(bits)]


def test_structural_candidate_bank_is_deduplicated_and_well_formed():
  relation = make_square_window_relation(
    4, 0, 4, x_bits=3, carry_out_bits=1
  )
  candidates = square_window_candidate_columns(relation)
  assert candidates
  columns = [column for _name, column in candidates]
  assert len(columns) == len(set(columns))
  assert all(len(column) == 1 << relation.input_count for column in columns)
