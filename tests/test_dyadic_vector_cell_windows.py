from scripts.search_dyadic_vector_cell_windows import (
  bind_output_columns, labeled_maxq2_maps, scalar_truth_code, truth_column,
)
from scripts.derive_dyadic_quadratic_gate_lift import Signal


def test_complete_labeled_maxq2_map_catalog():
  maps = labeled_maxq2_maps()
  assert len(maps) == 1628
  assert len({code for code, _canonical in maps}) == 1628


def test_scalar_truth_codes_decode_vector_outputs():
  # (xor, and) for two meaningful inputs; third input is ignored.
  words = tuple(
    ((word & 1) ^ ((word >> 1) & 1))
    | (((word & 1) & ((word >> 1) & 1)) << 1)
    for word in range(8)
  )
  vector_code = sum(value << (2 * word) for word, value in enumerate(words))
  assert scalar_truth_code(vector_code, 0) == 0b01100110
  assert scalar_truth_code(vector_code, 1) == 0b10001000


def test_truth_column_composes_three_cut_signals():
  rows = 8
  inputs = tuple(
    sum(((row >> bit) & 1) << row for row in range(rows))
    for bit in range(3)
  )
  parity_code = 0b10010110
  column = truth_column(inputs, parity_code, rows)
  assert tuple((column >> row) & 1 for row in range(rows)) == tuple(
    row.bit_count() & 1 for row in range(rows)
  )


def test_output_binding_identifies_complements_without_new_states():
  rows = 3
  survivor = Signal("x", 0b001, 1, "input")
  bound = bind_output_columns((0b001, 0b110), [survivor], rows)
  assert bound == ((), (0, 0), (0, 1))


def test_novel_complement_pair_uses_one_physical_state():
  rows = 3
  survivor = Signal("x", 0b001, 1, "input")
  novel, bindings, phases = bind_output_columns(
    (0b010, 0b101), [survivor], rows,
  )
  assert novel == (0b010,)
  assert bindings == (1, 1)
  assert phases == (0, 1)
