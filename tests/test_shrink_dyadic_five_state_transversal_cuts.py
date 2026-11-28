from scripts.shrink_dyadic_five_state_transversal_cuts import (
  _selected_indices,
)


def test_selected_indices_use_the_requested_fiber_label():
  labels = ((1, 3), (2, 7))
  packed = (4, 5)
  assert _selected_indices((0, 1), (1, 0), labels, packed) == [4 * 32 + 3, 5 * 32 + 2]
