from scripts.search_canonical_multiplication_state import (
  canonical_seed,
  canonical_state,
)


def test_canonical_state_has_one_puncture_inside_threshold_class():
  classes = {}
  for first in range(8):
    for second in range(8):
      state = canonical_state(first, second)
      classes[state] = classes.get(state, 0) + 1
  assert classes == {(0, 0): 48, (1, 0): 15, (1, 1): 1}
  assert canonical_state(5, 3) == (1, 1)


def test_canonical_seed_locks_state_for_both_exact_widths():
  for second_width, auxiliaries in ((3, 4), (4, 7)):
    columns = canonical_seed(second_width)
    assert len(columns) == auxiliaries
    product_width = 3 + second_width
    for first in range(8):
      for second in range(1 << second_width):
        row = int(
          f"{first:03b}{second:0{second_width}b}{first * second:0{product_width}b}",
          2,
        )
        assert tuple(column[row] for column in columns[:2]) == canonical_state(
          first, second & 0b111
        )
