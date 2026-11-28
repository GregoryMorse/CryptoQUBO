from sat_qubo.relation_cell_catalog import (
  bounded_vector_relation_cells, maxq2_vector_relation_cells,
)


def test_all_labeled_vector_cells_transport_and_audit():
  cells = maxq2_vector_relation_cells()
  assert len(cells) == 1628
  assert len({cell.code for cell in cells}) == 1628
  assert all(max(map(abs, cell.coefficients)) <= 2 for cell in cells)


def test_noncanonical_orbit_member_has_transported_certificate():
  cell = next(cell for cell in maxq2_vector_relation_cells()
              if cell.code != cell.canonical_code)
  cell.audit()
  assert cell.record()["verified"] is True


def test_identified_outputs_are_folded_and_reaudited():
  cell = maxq2_vector_relation_cells()[0]
  folded = cell.identified_qubo((0, 1, 2, 3, 3))
  assert folded["distinct_variables"] == [0, 1, 2, 3]
  assert folded["maximum_absolute_coefficient"] >= 0


def test_complemented_and_opposite_phase_ports_fold_exactly():
  cell = maxq2_vector_relation_cells()[37]
  folded = cell.identified_qubo(
    (0, 1, 2, 3, 3), (1, 0, 1, 0, 1),
  )
  assert folded["port_phases"] == [1, 0, 1, 0, 1]
  assert folded["distinct_variables"] == [0, 1, 2, 3]


def test_complete_maxq4_catalog_is_solver_free_and_larger():
  cells = bounded_vector_relation_cells(4)
  assert len(cells) == 7720
  assert len(cells) > len(maxq2_vector_relation_cells())
  assert all(max(map(abs, cell.coefficients)) <= 4 for cell in cells)


def test_complete_maxq8_catalog_is_solver_free_and_larger():
  cells = bounded_vector_relation_cells(8)
  assert len(cells) == 11568
  assert len(cells) > len(bounded_vector_relation_cells(4))
  assert all(max(map(abs, cell.coefficients)) <= 8 for cell in cells)


def test_higher_bound_preserves_best_lower_bound_certificates():
  q2 = {cell.code: cell for cell in maxq2_vector_relation_cells()}
  q16 = {cell.code: cell for cell in bounded_vector_relation_cells(16)}
  assert len(q16) == 12424
  for code, cell in q2.items():
    assert q16[code].coefficient_bound <= 2
    assert q16[code].coefficients == cell.coefficients
