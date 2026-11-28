from compiler.multiplication_qubo import _THREE_BY_THREE_FOUR_AUX_LABELS
from scripts.search_recurrence_compatible_mul3x4 import recurrence_seed


def test_recurrence_seed_locks_the_four_learned_core_coordinates():
  columns = recurrence_seed()
  assert len(columns) == 7
  assert all(len(column) == 1 << 14 for column in columns)
  for first in range(8):
    for second in range(16):
      row = int(f"{first:03b}{second:04b}{first * second:07b}", 2)
      label = _THREE_BY_THREE_FOUR_AUX_LABELS[
        8 * first + (second & 0b111)
      ]
      assert tuple(column[row] for column in columns[:4]) == tuple(
        (label >> (3 - coordinate)) & 1 for coordinate in range(4)
      )
