from compiler.atom_qubo import evaluate_qubo, qubo_features
from sat_qubo.binary_square import (
  HISTORICAL_BINARY_SQUARE_AUXILIARY_SUPPORTS,
  KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS,
  SCHOOLBOOK_CARRY_BINARY_SQUARE_AUXILIARY_SUPPORTS,
  binary_square_auxiliary_columns,
  binary_square_relation_table,
  binary_square_semantic_bits,
  square_column_trace,
)
from scripts.search_binary_square_two_bit_lift import (
  _assemble,
  _four_layer_energies,
)


def test_square_column_recurrence_reconstructs_every_small_square():
  for width in range(1, 9):
    for x in range(1 << width):
      trace = square_column_trace(x, width)
      assert sum(column.output << column.index for column in trace) == x * x
      assert all(
        column.total == column.output + 2 * column.carry_out
        for column in trace
      )
      assert all(
        trace[index - 1].carry_out == trace[index].carry_in
        for index in range(1, len(trace))
      )


def test_binary_square_relation_table_uses_msb_semantic_order():
  width = 3
  table = binary_square_relation_table(width)
  assert len(table) == 1 << (3 * width)
  for x in range(1 << width):
    semantic = binary_square_semantic_bits(x, width)
    index = sum(bit << (len(semantic) - 1 - i)
                for i, bit in enumerate(semantic))
    assert table[index]
  assert sum(table) == 1 << width


def test_recovered_auxiliary_columns_only_mark_valid_squares():
  for width, supports in KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS.items():
    table = binary_square_relation_table(width)
    columns = binary_square_auxiliary_columns(width)
    assert len(columns) == len(supports)
    for column, support in zip(columns, supports):
      assert all(not value or table[index]
                 for index, value in enumerate(column))
      output_bits = 2 * width
      observed = {
        index >> output_bits
        for index, value in enumerate(column)
        if value
      }
      assert observed == set(support)


def test_width_four_auxiliary_is_low_three_bit_residue():
  support = KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS[4][0]
  assert tuple(x for x in range(16) if x % 8 == 5) == support


def test_width_five_codebook_retains_width_four_coordinate():
  old = frozenset(KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS[4][0])
  lifted = KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS[5][0]
  assert tuple(x for x in range(32) if (x & 15) in old) == lifted
  assert (
    KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS[5]
    != HISTORICAL_BINARY_SQUARE_AUXILIARY_SUPPORTS[5]
  )


def test_first_auxiliary_is_a_width_independent_visible_product():
  for width in range(4, 9):
    support = tuple(
      x for x in range(1 << width)
      if ((x >> 2) & 1) * ((x * x >> 3) & 1)
    )
    assert support == tuple(x for x in range(1 << width) if x % 8 == 5)


def test_schoolbook_carry_codebook_has_documented_coordinates():
  width_four, width_five = (
    SCHOOLBOOK_CARRY_BINARY_SQUARE_AUXILIARY_SUPPORTS[width]
    for width in (4, 5)
  )
  assert width_four[0] == tuple(
    value for value in range(16)
    if value >> 1 & 1 and value >> 2 & 1
  )
  assert width_five[0] == tuple(
    value for value in range(32)
    if value >> 1 & 1 and value >> 2 & 1
  )
  assert width_five[1] == tuple(
    value for value in range(32)
    if square_column_trace(value, 5)[7].carry_in >= 1
  )


def test_joint_two_bit_layer_assembly_matches_ordinary_qubo_order():
  base_variables = 3
  base = (7, -2, 3, 5, 11, -13, 17)
  first = (19, -23, 29, -31)
  second = (37, 41, -43, 47)
  cross = -53
  coefficients = _assemble(
    base, first, second, cross, base_variables
  )
  for row in range(1 << (base_variables + 2)):
    bits = tuple(
      (row >> shift) & 1
      for shift in reversed(range(base_variables + 2))
    )
    semantic, first_bit, second_bit = bits[:-2], bits[-2], bits[-1]
    expected = (
      sum(
        coefficient * feature
        for coefficient, feature in zip(base, qubo_features(semantic))
      )
      + first_bit * sum(
        coefficient * feature
        for coefficient, feature in zip(first, (1, *semantic))
      )
      + second_bit * sum(
        coefficient * feature
        for coefficient, feature in zip(second, (1, *semantic))
      )
      + cross * first_bit * second_bit
    )
    assert evaluate_qubo(coefficients, bits) == expected


def test_joint_two_bit_layers_are_in_binary_label_order():
  assert _four_layer_energies(10, 3, 5, 7) == (10, 15, 13, 25)
