from scripts.search_mul4_streaming_continuation import sparse_operand_shear


def test_sparse_operand_shear_transfers_low_three_bit_event():
  input_count = 8
  columns = (tuple(0 for _ in range(1 << input_count)),) * 2
  sheared = sparse_operand_shear(
    columns, input_count, 7, 2, (1,), operand_bits=3
  )

  assert not any(sheared[0])
  assert sum(sheared[1]) == 4
  assert sheared[1][(7 << 4) | 2]
  assert sheared[1][(15 << 4) | 10]
  assert not sheared[1][(6 << 4) | 2]


def test_sparse_operand_shear_can_select_exact_four_bit_pair():
  input_count = 8
  columns = (tuple(0 for _ in range(1 << input_count)),)
  sheared = sparse_operand_shear(
    columns, input_count, 15, 10, (0,), operand_bits=4
  )

  assert sum(sheared[0]) == 1
  assert sheared[0][(15 << 4) | 10]
