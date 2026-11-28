from scripts.search_mul4_streaming_output_bit import (
  mul4_streaming_output_bit_problem,
)
from compiler.multiplication_window_qubo import (
  low_three_column_state_exposing_tile,
)


def test_each_mul4_high_output_bit_has_the_exact_core_care_set():
  for output_bit in range(3, 8):
    table, care = mul4_streaming_output_bit_problem(output_bit)
    assert len(table) == len(care) == 1 << 14
    assert sum(care) == 256 * 2
    assert sum(valid and cared for valid, cared in zip(table, care)) == 256

  table, care = mul4_streaming_output_bit_problem(3)
  core = low_three_column_state_exposing_tile()
  for first in range(16):
    for second in range(16):
      low = first * second & 7
      semantic = (
        tuple(first >> bit & 1 for bit in range(3))
        + tuple(second >> bit & 1 for bit in range(3))
        + tuple(low >> bit & 1 for bit in range(3))
      )
      for label in range(32):
        state = tuple(label >> (4 - bit) & 1 for bit in range(5))
        row = (first << 10) | (second << 6) | (label << 1)
        assert care[row] == (core.energy(semantic + state) == 0)
