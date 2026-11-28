from __future__ import annotations

from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient
from scripts.search_dyadic_application_hensel_paths import (
  _matrix_columns,
  _parity_signature,
  _target_obstruction,
)
from scripts.search_dyadic_column_dependent_triples import (
  _dependent_signature_classes,
)
from scripts.search_dyadic_column_hensel_paths import (
  _minimum_application_cover,
)
from scripts.search_dyadic_quotient_module_cells import CellApplication
from scripts.search_dyadic_relation_cell_beam import Step


def test_packed_parity_signature_matches_compiled_syndrome() -> None:
  matrix = (
    (1, 0), (0, 1), (1, 1), (1, 0), (0, 1),
  )
  quotient = compile_full_rank_power_two_quotient(matrix, 16)
  columns = _matrix_columns(quotient)
  value = 0b10110
  packed = _parity_signature(quotient, columns, value)
  syndrome = quotient.syndrome(tuple((value >> row) & 1
                                     for row in range(len(matrix))))
  expected = sum((entry & 1) << row
                 for row, entry in zip(quotient.free_rows, syndrome))
  assert packed == expected


def test_target_obstruction_uses_first_nonzero_2adic_level() -> None:
  matrix = ((1,), (1,), (1,))
  quotient = compile_full_rank_power_two_quotient(matrix, 16)
  represented, obstruction = _target_obstruction(quotient, (1, 5, 9))
  assert represented == 2
  assert obstruction == 0b010


def test_dependent_signature_classes_are_rank_deficient_and_cover_target() -> None:
  groups = {0: (1,), 0b0011: (2,), 0b0101: (3,), 0b0110: (4,)}
  target = 0b0011
  classes = _dependent_signature_classes(groups, target)
  assert (0, target, target) in classes
  assert (target, 0b0101, 0b0110) in classes
  assert all(
    target in {0, first, second, first ^ second}
    and third in {0, first, second, first ^ second}
    for first, second, third in classes
  )


def test_minimum_application_cover_never_introduces_outside_state() -> None:
  applications = (
    CellApplication((10,), Step(1, (1, 2, 3), (10, 1))),
    CellApplication((20,), Step(2, (1, 2, 3), (20, 1))),
    CellApplication((10, 20), Step(3, (1, 2, 3), (10, 20))),
    CellApplication((10, 30), Step(4, (1, 2, 3), (10, 30))),
  )
  assert _minimum_application_cover((10, 20), applications, 2) == (2,)
  assert _minimum_application_cover((10,), applications[3:], 2) is None
