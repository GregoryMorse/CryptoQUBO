from scripts.search_mul3x4_nine_aux_alternating import (
  multiplication_3x4_relation,
  rank_nine_quotient_columns,
  ten_auxiliary_labels,
)


def test_windowed_ten_bit_labels_and_collision_free_projection():
  labels = ten_auxiliary_labels()
  valid_rows = []
  for left in range(8):
    for right in range(16):
      output = left * right
      semantic = left | (right << 3) | (output << 7)
      bits = tuple((semantic >> bit) & 1 for bit in range(14))
      assert multiplication_3x4_relation(*bits)
      valid_rows.append(semantic)
  source = {labels[row] for row in valid_rows}
  assert len(source) == 75
  columns = rank_nine_quotient_columns(65)
  projected = {
    tuple(column[row] for column in columns) for row in valid_rows
  }
  assert len(columns) == 9
  assert len(projected) == len(source)
