from scripts.probe_compact_square_radices import output_pool, square_table


def test_modulus13_has_three_bit_output_cover():
  bases, audit = output_pool(13)
  assert audit['information_width'] == 3
  assert audit['output_width'] == 3
  assert (1,3,9) in bases or (4,10,12) in bases


def test_square_table_groups_every_input_with_compressed_output():
  bits, matrix, margins, groups = square_table(13, (1,2,4,5), (1,3,9))
  assert len(groups) == 13
  assert all(len(group) for group in groups)
  for value, group in enumerate(groups):
    for row in group:
      assert margins[row] == 0
      x = sum(a*b for a,b in zip(bits[row,:4], (1,2,4,5))) % 13
      y = sum(a*b for a,b in zip(bits[row,4:], (1,3,9))) % 13
      assert x == value and y == value*value%13
