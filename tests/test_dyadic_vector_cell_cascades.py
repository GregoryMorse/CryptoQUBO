from scripts.search_dyadic_vector_cell_cascades import (
  _admit_decoder_set, _essential_inputs, _fold_sum, information_rich_cells,
)


def test_essential_input_count():
  assert _essential_inputs(0) == 0
  assert _essential_inputs(0b10101010) == 1
  assert _essential_inputs(0b10010110) == 3


def test_information_rich_library_is_stable_and_nontrivial():
  cells = information_rich_cells(4, 8)
  assert len(cells) == 8
  assert len({cell.code for cell in cells}) == 8
  assert {cell.coefficient_bound for cell in cells} & {1, 2}
  assert any(cell.coefficient_bound in (3, 4) for cell in cells)


def test_fold_sum_accumulates_shared_fields_and_couplers():
  first = {
    "constant": 1, "distinct_variables": [2, 3], "linear": [1, -1],
    "quadratic": [[0, 1, 2]],
  }
  second = {
    "constant": 0, "distinct_variables": [2, 3], "linear": [2, 1],
    "quadratic": [[0, 1, -1]],
  }
  result = _fold_sum((first, second))
  assert result["constant"] == 1
  assert result["linear"] == [[2, 3]]
  assert result["quadratic"] == [[2, 3, 1]]


def test_incompatible_realization_does_not_poison_decoder_deduplication():
  seen = set()
  assert not _admit_decoder_set(
    seen, (10, 20), {"maximum_absolute_coefficient": 5}, 4,
  )
  assert not seen
  assert _admit_decoder_set(
    seen, (10, 20), {"maximum_absolute_coefficient": 4}, 4,
  )
  assert seen == {(10, 20)}
