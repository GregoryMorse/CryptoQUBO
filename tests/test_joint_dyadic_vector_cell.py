import json

import pytest

from scripts.search_joint_dyadic_vector_cell import (
  _cell_energy, _truth_column, exact_cell_separator, verify_cell,
  exact_quadratic_farkas_core,
)
from scripts.scan_joint_dyadic_vector_cell_inputs import _write
from scripts.search_dyadic_vector_cell_logic_benders import (
  certified_resume_decisions, output_orbit,
)
from scripts.search_dyadic_relation_cell_beam import BeamState, _rank
from scripts.derive_dyadic_quadratic_gate_lift import Signal


def test_truth_column_packs_rows_little_endian():
  assert _truth_column((1, 0, 1, 1)) == 0b1101


def test_cell_energy_uses_constant_linear_quadratic_order():
  # Q = 1 - x - y + xy is zero only at x=y=1.
  q = (1, -1, -1, 1)
  assert _cell_energy(q, 0, 0, 1, 1) == 1
  assert _cell_energy(q, 0, 1, 1, 1) == 0
  assert _cell_energy(q, 1, 0, 1, 1) == 0
  assert _cell_energy(q, 1, 1, 1, 1) == 0


def test_verify_cell_accepts_copy_relation():
  # (x-y)^2 in [1,x,y,xy] feature order.
  verify_cell((0, 1), (0, 1, 1, -2), 1, 1)


def test_verify_cell_rejects_bad_gap():
  with pytest.raises(AssertionError, match="separated"):
    verify_cell((0, 1), (0, 0, 0, 0), 1, 1)


def test_exact_cell_separator_recovers_copy_relation():
  coefficients = exact_cell_separator((0, 1), 1, 1)
  assert coefficients is not None
  verify_cell((0, 1), coefficients, 1, 1)


def test_exact_farkas_core_certifies_xor_graph_obstruction():
  words = (0, 1, 1, 0)
  assert exact_cell_separator(words, 2, 1) is None
  core = exact_quadratic_farkas_core(words, 2, 1)
  assert 1 <= len(core) <= 4


def test_resume_revalidates_obstruction_and_rejects_foreign_window(tmp_path):
  words = (0, 1, 1, 0)
  core = exact_quadratic_farkas_core(words, 2, 1)
  path = tmp_path / 'resume.json'
  path.write_text(json.dumps({
    'exponent': 8, 'removed_indices': [2, 3], 'input_indices': [0, 1],
    'decisions': [{'quadratically_feasible': False,
                   'farkas_core_certified': True,
                   'truth_words': words, 'farkas_core_patterns': core}],
  }))
  decisions = certified_resume_decisions(path, 8, (2, 3), (0, 1), 2, 1)
  assert len(decisions) == 1
  assert decisions[0]['revalidated_resume']
  with pytest.raises(ValueError, match='different dyadic window'):
    certified_resume_decisions(path, 9, (2, 3), (0, 1), 2, 1)


def test_resume_does_not_trust_incorrect_saved_core(tmp_path):
  path = tmp_path / 'bad_resume.json'
  path.write_text(json.dumps({
    'exponent': 8, 'removed_indices': [2], 'input_indices': [0],
    'decisions': [{'quadratically_feasible': False,
                   'farkas_core_certified': True,
                   'truth_words': [0, 1], 'farkas_core_patterns': [0, 1]}],
  }))
  with pytest.raises(AssertionError, match='no Farkas certificate'):
    certified_resume_decisions(path, 8, (2,), (0,), 1, 1)


def test_scan_checkpoint_write_is_atomic(tmp_path):
  target = tmp_path / "result.json"
  _write(target, {"status": "running"})
  assert target.read_text(encoding="utf-8").endswith("\n")
  assert json.loads(target.read_text(encoding="utf-8"))["status"] == "running"


def test_output_orbit_contains_swap_and_complements():
  orbit = output_orbit((0, 1, 2, 3), 2)
  assert len(orbit) == 8
  assert (0, 2, 1, 3) in orbit
  assert (3, 2, 1, 0) in orbit


def test_exact_relation_beam_rank_preserves_nullspace_lift():
  rows = 4
  full = (1 << rows) - 1
  targets = tuple(pow(1 + 2 * row, -1, 8) for row in range(rows))
  survivors = [
    Signal(f"s{index}", column, 0, "test")
    for index, column in enumerate((9, 3, 3, 10))
  ]
  cache = {}
  rank = _rank(
    BeamState((), ()), survivors, (), full, 3, targets, cache, True,
  )
  assert rank[0] == -3
