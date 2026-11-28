from scripts.exactify_sparse_shear_multiplier import sheared_columns


def test_sparse_shear_changes_only_requested_valid_row():
  original = sheared_columns(3, 7, 7, (0, 2))
  restored = sheared_columns(3, 7, 7, ())
  row = int(f"{7:03b}{7:03b}{49:06b}", 2)
  for coordinate in range(4):
    differences = [
      index for index, (left, right) in enumerate(
        zip(original[coordinate], restored[coordinate])
      ) if left != right
    ]
    assert differences == ([row] if coordinate in (0, 2) else [])
