from __future__ import annotations

import itertools

import numpy as np

from scripts.construct_leaf_cyclic_projection import (
  automatic_gap_lift_bases,
  construct,
  orthogonal_null_projector,
)


def test_null_projector_annihilates_equalities():
  equalities = np.asarray(((1, 1, 0), (0, 1, 1)), dtype=float)
  projector = orthogonal_null_projector(equalities)
  assert np.max(np.abs(equalities @ projector)) < 1e-10


def test_cyclic_projection_finds_toy_halfspace_intersection():
  features = np.asarray(((1, 0), (0, 1), (1, 1)), dtype=np.int8)
  margins = np.asarray((0, 1, 1), dtype=np.int8)
  q, history, status = construct(
    features, margins, (0,), iterations=20, batch=2, sweeps=4,
    tolerance=1e-10, relaxation=1.0, coefficient_bound=None, initial=None,
  )
  assert status == "feasible"
  assert np.min(features @ q - margins) >= -1e-10
  assert history[-1]["selected_residual"] < 1e-10


def test_cyclic_projection_respects_coefficient_box():
  features = np.asarray(((1, 0), (0, 1), (1, 1)), dtype=np.int8)
  margins = np.asarray((0, 1, 1), dtype=np.int8)
  q, _history, status = construct(
    features, margins, (0,), iterations=40, batch=2, sweeps=8,
    tolerance=1e-10, relaxation=1.0, coefficient_bound=1.0, initial=None,
  )
  assert status == "feasible"
  assert np.max(np.abs(q)) <= 1.0 + 1e-10


def test_automatic_gap_lift_constructs_complete_target_bases():
  source = {
    "modulus": 7,
    "left_basis": [1, 2, 4],
    "right_basis": [1, 2, 4],
  }
  left, right = automatic_gap_lift_bases(source, 11)
  assert left == right == (1, 2, 4, 4)
  reachable = {sum(weight for bit, weight in zip(word, left) if bit)
               for word in itertools.product((0, 1), repeat=4)}
  assert set(range(12)) <= reachable
