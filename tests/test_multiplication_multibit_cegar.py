from scripts.search_multiplication_multibit_cegar import seed_columns


def test_seed_families_have_the_requested_width_and_valid_row_support():
  cases = (
    (3, 3, 3, "three-by-three-drop"),
    (2, 3, 2, "two-by-three-drop"),
    (2, 4, 3, "two-by-four-drop"),
    (2, 5, 5, "two-by-five-patch-or"),
    (2, 5, 4, "two-by-five-drop"),
  )
  for first_bits, second_bits, width, kind in cases:
    columns = seed_columns(first_bits, second_bits, width, kind, 0)
    assert len(columns) == width
    assert all(len(column) == 1 << (2 * (first_bits + second_bits)) for column in columns)
    assert all(set(column) <= {0, 1} for column in columns)


def test_drop_seed_really_removes_each_source_coordinate():
  for kind, widths in (("three-by-three-drop", (3, 3)), ("two-by-four-drop", (2, 4))):
    variants = [seed_columns(*widths, 3, kind, drop) for drop in range(4)]
    assert len(set(variants)) == 4

  variants = [
    seed_columns(2, 3, 2, "two-by-three-drop", drop)
    for drop in range(3)
  ]
  assert len(set(variants)) == 3

  variants = [
    seed_columns(2, 5, 4, "two-by-five-drop", drop)
    for drop in range(5)
  ]
  assert len(set(variants)) == 5
