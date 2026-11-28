from compiler.multiplication_window_qubo import (
  low_three_column_multiplication_tile,
  low_three_column_streaming_tile,
  low_three_column_six_state_tile,
  low_three_column_state_exposing_tile,
  low_two_column_multiplication_tile,
  make_multiplication_window_relation,
  multiplication_window_candidate_columns,
)
from itertools import product


def _relation_value(relation, assignment):
  row = 0
  for name in relation.variable_names:
    row = row << 1 | int(assignment[name])
  return relation.table[row]


def test_mined_low_corner_macro_is_an_exact_one_auxiliary_relation():
  tile = low_two_column_multiplication_tile()
  assert tile.local_auxiliaries == 1
  assert tile.maximum_absolute_coefficient == 8
  for semantic in product((0, 1), repeat=7):
    energies = [
      tile.energy(semantic + (auxiliary,))
      for auxiliary in (0, 1)
    ]
    assert min(energies) >= 0
    assert (min(energies) == 0) == tile.is_valid(semantic + (0,))


def test_mined_low_three_column_macro_saves_one_product_witness():
  tile = low_three_column_multiplication_tile()
  assert tile.local_auxiliaries == 4
  assert tile.maximum_absolute_coefficient == 256
  for assignment in product((0, 1), repeat=len(tile.qubo.variables)):
    energy = tile.energy(assignment)
    assert energy >= 0
    if energy == 0:
      assert tile.is_valid(assignment)
  for left in range(8):
    for right in range(8):
      low_total = sum(
        (
          (left >> first & 1)
          & (right >> second & 1)
        ) << (first + second)
        for first in range(3)
        for second in range(3)
        if first + second < 3
      )
      semantic = (
        tuple(left >> bit & 1 for bit in range(3))
        + tuple(right >> bit & 1 for bit in range(3))
        + tuple(low_total >> bit & 1 for bit in range(3))
        + (low_total >> 3 & 1, low_total >> 4 & 1)
      )
      minimum = min(
        tile.energy(semantic + auxiliary)
        for auxiliary in product((0, 1), repeat=4)
      )
      assert minimum == 0


def test_low_three_column_streaming_state_projects_exactly():
  tile = low_three_column_six_state_tile()
  assert tile.local_auxiliaries == 6
  assert tile.maximum_absolute_coefficient == 256
  multiplicities = []
  for left in range(8):
    for right in range(8):
      expected = (left * right) & 0b111
      for low in range(8):
        semantic = (
          tuple(left >> bit & 1 for bit in range(3))
          + tuple(right >> bit & 1 for bit in range(3))
          + tuple(low >> bit & 1 for bit in range(3))
        )
        zero_states = [
          state for state in product((0, 1), repeat=6)
          if tile.energy(semantic + state) == 0
        ]
        assert bool(zero_states) == (low == expected)
        if low == expected:
          multiplicities.append(len(zero_states))
          low_column_total = sum(
            (
              ((left >> first) & 1) & ((right >> second) & 1)
            ) << (first + second)
            for first in range(3)
            for second in range(3)
            if first + second < 3
          )
          expected_carry = low_column_total >> 3
          assert {
            state[0] | (state[1] << 1) for state in zero_states
          } == {expected_carry}
  # The mined certificate has one harmless alternate product witness at 7*7.
  assert multiplicities.count(1) == 63
  assert multiplicities.count(2) == 1


def test_rank_five_low_three_column_stream_projects_exactly():
  tile = low_three_column_streaming_tile()
  assert tile.local_auxiliaries == 5
  assert tile.maximum_absolute_coefficient == 42
  multiplicities = []
  for left in range(8):
    for right in range(8):
      for low in range(8):
        semantic = (
          tuple(left >> bit & 1 for bit in range(3))
          + tuple(right >> bit & 1 for bit in range(3))
          + tuple(low >> bit & 1 for bit in range(3))
        )
        zero_states = [
          state for state in product((0, 1), repeat=5)
          if tile.energy(semantic + state) == 0
        ]
        assert bool(zero_states) == (low == (left * right) & 7)
        if zero_states:
          multiplicities.append(len(zero_states))
          low_total = sum(
            (
              ((left >> first) & 1) & ((right >> second) & 1)
            ) << (first + second)
            for first in range(3)
            for second in range(3)
            if first + second < 3
          )
          carry = low_total >> 3
          carry1 = carry >> 1 & 1
          assert carry1 == int(left == right == 7)
          symbolic_state = (
            carry & 1,
            ((left & 1) & (right >> 1 & 1)) ^ carry1,
            ((left & 1) & (right >> 2 & 1)) ^ carry1,
            (left >> 1 & 1) & (right >> 1 & 1),
            ((left >> 2 & 1) & (right & 1)) ^ carry1,
          )
          assert tile.energy(semantic + symbolic_state) == 0
  assert multiplicities == [1] * 64


def test_rank_five_state_interface_has_the_same_exact_zero_set():
  hidden = low_three_column_streaming_tile()
  exposed = low_three_column_state_exposing_tile()
  assert exposed.local_auxiliaries == 0
  assert len(exposed.output_names) == 8
  assert exposed.qubo.variables == hidden.qubo.variables
  assert exposed.qubo.linear == hidden.qubo.linear
  assert exposed.qubo.quadratic == hidden.qubo.quadratic
  for assignment in product((0, 1), repeat=14):
    energy = exposed.energy(assignment)
    assert energy >= 0
    assert (energy == 0) == exposed.is_valid(assignment)


def test_two_carry_aware_windows_compose_to_three_by_four_multiplication():
  low = make_multiplication_window_relation(
    3, 4, 0, 2, carry_out_bits=1
  )
  high = make_multiplication_window_relation(
    3, 4, 2, 7, carry_in_bits=1
  )
  for left in range(8):
    for right in range(16):
      result = left * right
      low_total = sum(
        (
          (left >> first & 1)
          & (right >> second & 1)
        ) << (first + second)
        for first in range(3)
        for second in range(4)
        if first + second < 2
      )
      carry = low_total >> 2
      low_assignment = {
        **{f"a{bit}": left >> bit & 1 for bit in range(3)},
        **{f"b{bit}": right >> bit & 1 for bit in range(4)},
        "y0": result & 1,
        "y1": result >> 1 & 1,
        "cout0": carry & 1,
      }
      # The cut at column two has a one-bit carry for a 3-by-4 product.
      assert carry <= 1
      assert _relation_value(low, low_assignment)
      high_assignment = {
        **{f"a{bit}": left >> bit & 1 for bit in range(3)},
        **{f"b{bit}": right >> bit & 1 for bit in range(4)},
        "cin0": carry,
        **{
          f"y{column}": result >> column & 1
          for column in range(2, 7)
        },
      }
      assert _relation_value(high, high_assignment)


def test_arbitrary_partial_product_subset_is_supported():
  relation = make_multiplication_window_relation(
    3,
    4,
    1,
    4,
    products=((0, 1), (1, 0), (1, 2), (2, 1)),
    carry_in_bits=1,
    carry_out_bits=2,
  )
  for expected, (left, right, carry_in, output, carry_out) in zip(
    relation.table, relation.row_values
  ):
    weighted = sum(
      (
        (left >> first & 1)
        & (right >> second & 1)
      ) << (first + second - relation.start)
      for first, second in relation.products
    )
    assert expected == (
      carry_in + weighted
      == output + (carry_out << relation.output_bits)
    )


def test_window_signal_library_contains_products_and_internal_carries():
  relation = make_multiplication_window_relation(
    3, 4, 0, 3, carry_out_bits=2
  )
  candidates = multiplication_window_candidate_columns(relation)
  names = {name for name, _column in candidates}
  assert "a0*b0" in names
  assert any(name.startswith("carry[2]") for name in names)
  assert len({column for _name, column in candidates}) == len(candidates)
  assert all(
    len(column) == 1 << relation.input_count
    for _name, column in candidates
  )
