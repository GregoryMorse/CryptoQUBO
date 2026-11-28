from scripts.search_mul3x4_six_aux_alternating import six_column_seed


def test_six_column_seed_dimensions():
  seed = six_column_seed(5)
  assert len(seed) == 6
  assert all(len(column) == 1 << 14 for column in seed)


def test_six_column_linear_quotient_kills_direction():
  direction = 0b1010000
  seed = six_column_seed(0, direction=direction)
  assert len(seed) == 6


def test_sparse_shear_is_applied_before_projection():
  baseline = six_column_seed(0)
  sheared = six_column_seed(
    0,
    shear_event=(7, 2),
    shear_coordinates=(2,),
  )
  row = int(f"{7:03b}{2:04b}{14:07b}", 2)
  differences = [
    (coordinate, index)
    for coordinate, (left, right) in enumerate(zip(baseline, sheared))
    for index, (old, new) in enumerate(zip(left, right))
    if old != new
  ]
  assert differences == [(1, row)]
