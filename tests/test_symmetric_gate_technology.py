from compiler.symmetric_gate_technology import (
  best_symmetric_gate_cell,
  load_symmetric_gate_technology,
  recognize_symmetric_truth_table,
)
from compiler.symmetric_qubo import symmetric_parity_gate_qubo


def _table(input_count, accepted, phases=0, output_complement=False):
  return tuple(
    int((row ^ phases).bit_count() in accepted) ^ int(output_complement)
    for row in range(1 << input_count)
  )


def test_catalog_cells_are_loaded_and_verified() -> None:
  cells = load_symmetric_gate_technology()
  cell = cells[(3, (1 << 0) | (1 << 2), 2)]
  assert cell.auxiliary_count == 2
  assert cell.maximum_absolute_coefficient <= 2
  assert cell.verify()


def test_recognizer_finds_irregular_symmetric_family_with_free_phases() -> None:
  result = recognize_symmetric_truth_table(
    _table(4, {0, 2, 3}, phases=0b1010, output_complement=True)
  )
  assert result is not None
  accepted, complemented, output_complement = result
  assert _table(4, set(accepted), sum(1 << bit for bit in complemented),
                output_complement) == _table(
    4, {0, 2, 3}, phases=0b1010, output_complement=True
  )


def test_universal_q2_fallback_covers_width_above_catalog() -> None:
  cell = best_symmetric_gate_cell(8, {0, 3, 5, 8}, 2)
  assert cell is not None
  assert cell.auxiliary_count == 24
  assert cell.maximum_absolute_coefficient <= 2
  assert cell.verify()


def test_cap_one_is_honestly_partial() -> None:
  assert best_symmetric_gate_cell(8, {1, 3, 7}, 1) is None


def test_parity_quotient_formula_has_compact_uniform_cap_eight() -> None:
  seven = symmetric_parity_gate_qubo(7, coefficient_cap=8)
  eight = symmetric_parity_gate_qubo(8, coefficient_cap=8)
  assert seven.encoding.auxiliary_count == 3
  assert eight.encoding.auxiliary_count == 4
  assert seven.audit()["max_abs_coefficient"] <= 8
  assert eight.audit()["max_abs_coefficient"] <= 8


def test_technology_mapper_prefers_parity_quotient_over_thermometer() -> None:
  cell = best_symmetric_gate_cell(7, (1, 3, 5, 7), 8)
  assert cell is not None
  assert cell.auxiliary_count == 3
  assert cell.maximum_absolute_coefficient <= 8
