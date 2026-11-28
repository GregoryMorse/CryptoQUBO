from scripts.enumerate_vector_output_unbounded_cells import solve_code
from scripts.search_dyadic_relation_cell_beam import (
  _functional_quotient, _truth_column_fast,
)
from scripts.search_dyadic_vector_cell_windows import truth_column
from sat_qubo.relation_cell_catalog import unbounded_vector_relation_cells


def test_lp_certificates_are_exactly_verified():
  assert solve_code(0)["verified"]
  assert solve_code(1)["status"] == "unsat"


def test_packed_truth_evaluation_matches_row_evaluation():
  rows = 16
  inputs = (0xAAAA, 0xCCCC, 0xF0F0)
  for code in (0, 1, 0x69, 0x96, 0xE8, 0xFF):
    assert _truth_column_fast(inputs, code, (1 << rows) - 1) == truth_column(
      inputs, code, rows,
    )


def test_complete_unbounded_catalog_and_functional_quotient():
  cells = unbounded_vector_relation_cells()
  assert len(cells) == 12_480
  assert len(_functional_quotient(cells)) == 1_570
