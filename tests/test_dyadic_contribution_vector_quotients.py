from scripts.search_dyadic_contribution_vector_quotients import (
  _apply_truth, _span_contains, _truth_code,
)


def test_truth_code_and_application() -> None:
  # First output is XOR of inputs 0 and 1; second copies input 2.
  vector = 0
  for word in range(8):
    output = ((word & 1) ^ ((word >> 1) & 1)) | (((word >> 2) & 1) << 1)
    vector |= output << (2 * word)
  assert _truth_code(vector, 0) == 0b01100110
  assert _truth_code(vector, 1) == 0b11110000
  columns = (0b10101010, 0b11001100, 0b11110000)
  assert _apply_truth(_truth_code(vector, 0), columns) == 0b01100110
  assert _apply_truth(_truth_code(vector, 1), columns) == 0b11110000


def test_span_membership() -> None:
  assert _span_contains((0b1010, 0b1100), 0b0110)
  assert not _span_contains((0b1010,), 0b1100)
