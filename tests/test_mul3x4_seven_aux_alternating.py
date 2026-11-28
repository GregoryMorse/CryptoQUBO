from scripts.search_mul3x4_seven_aux_alternating import seven_column_seed


def test_seven_column_seed_dimensions():
  seed = seven_column_seed(6)
  assert len(seed) == 7
  assert all(len(column) == 1 << 14 for column in seed)
