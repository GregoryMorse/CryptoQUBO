from __future__ import annotations

import json
import itertools
from pathlib import Path

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  qubo_energy,
)
from scripts.search_alternating_full_modular_qubo import (
  active_face_integer_coefficients,
  certificate_initial_codebook,
  flat_to_modular_coefficients,
  load_initial_certificate,
  primitive_integer_coefficients,
  truth_table,
)

import numpy as np


ROOT = Path(__file__).resolve().parents[1]


def test_primitive_integer_coefficients_rationalizes_and_reduces():
  assert primitive_integer_coefficients((0.5, -1.0, 1.5)) == (1, -2, 3)


def test_active_face_reconstruction_is_exact():
  features = np.asarray(((1, 0), (0, 1), (1, 1)), dtype=np.int8)
  margins = np.asarray((0, 1, 1), dtype=np.int8)
  assert active_face_integer_coefficients(
    (0.0, 1.0), features, margins, (0,),
  ) == (0, 1)


def test_auxiliary_truth_table_and_coefficient_order():
  problem = ExistentialModularMultiplicationProblem(
    5, 1, (1, 2, 2), (1, 2, 2),
  )
  bits, features, _margins, _semantics, groups = truth_table(
    problem, auxiliary_bits=1,
  )
  assert len(bits) == 1 << 7
  assert all(len(group) % 2 == 0 for group in groups)
  flat = tuple(range(1, features.shape[1] + 1))
  modular = flat_to_modular_coefficients(flat, problem.n, 1)
  for row, word in enumerate(bits):
    original = tuple(map(int, word[:problem.n]))
    auxiliary = tuple(map(int, word[problem.n:]))
    assert int(features[row] @ flat) == qubo_energy(
      modular, original, auxiliary,
    )


def test_campaign_certificate_loader_promotes_parent_fields():
  certificate = load_initial_certificate(
    ROOT / "research_results/maxq2_tournament/linear_leaf_lift_20260813/"
    "round9/p25/q8_aux0.json"
  )
  assert certificate["modulus"] == 25
  assert certificate["target"] == 1
  assert certificate["auxiliary_bits"] == 0
  assert certificate["left_basis"][-1] == 2


def test_p23_certificate_initializes_every_p29_lift_fiber():
  certificate = load_initial_certificate(
    ROOT / "research_results/maxq2_tournament/"
    "p23_fixed_transversal_free_aux_20260812/polish/"
    "p23_q2_polished.json"
  )
  problem = ExistentialModularMultiplicationProblem(
    29, 1,
    tuple(certificate["left_basis"]) + (6,),
    tuple(certificate["right_basis"]) + (6,),
  )
  bits, _features, _margins, _semantics, groups = truth_table(problem)
  selected = certificate_initial_codebook(
    problem, bits, groups, certificate,
  )
  assert len(selected) == 28
  assert all(row in group for row, group in zip(selected, groups))


def test_certificate_projection_accepts_a_split_lift_suffix():
  certificate = load_initial_certificate(
    ROOT / "research_results/maxq2_tournament/linear_leaf_lift_20260813/"
    "polish/p27_q4.json"
  )
  problem = ExistentialModularMultiplicationProblem(
    29, 1,
    tuple(certificate["left_basis"]) + (1, 1),
    tuple(certificate["right_basis"]) + (1, 1),
  )
  bits, _features, _margins, _semantics, groups = truth_table(problem)
  selected = certificate_initial_codebook(
    problem, bits, groups, certificate,
  )
  assert len(selected) == 28
  assert all(row in group for row, group in zip(selected, groups))


def test_certificate_projection_accepts_an_asymmetric_lift():
  certificate = load_initial_certificate(
    ROOT / "research_results/maxq2_tournament/linear_leaf_lift_20260813/"
    "polish/p27_q4.json"
  )
  problem = ExistentialModularMultiplicationProblem(
    27, 1,
    tuple(certificate["left_basis"]) + (27,),
    tuple(certificate["right_basis"]),
    _coverage_proved=True,
  )
  bits, _features, _margins, _semantics, groups = truth_table(problem)
  selected = certificate_initial_codebook(
    problem, bits, groups, certificate,
  )
  assert len(selected) == 18
  assert all(row in group for row, group in zip(selected, groups))
