from scripts.search_mul2x4_four_aux_alternating import quotient_seed


def test_all_five_state_quotients_have_four_boolean_columns():
  for direction in range(1, 32):
    columns = quotient_seed(direction)
    assert len(columns) == 4
    assert all(len(column) == 1 << 12 for column in columns)
    assert all(set(column) <= {0, 1} for column in columns)


def test_coordinate_directions_delete_the_selected_coordinate():
  # Bit 4 is the first code coordinate in the MSB-first convention.
  deleted_first = quotient_seed(0b10000)
  deleted_last = quotient_seed(0b00001)
  assert deleted_first != deleted_last
