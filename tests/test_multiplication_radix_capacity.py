import itertools

import numpy as np

from sat_qubo.modular_qubo import qubo_energy
from scripts.rank_multiplication_radix_capacity import (
  candidate_bases,
  conflict_incidence,
  fiber_geometry,
  radix_moments,
)
from scripts.search_radix_multiplication_joint_milp import (
  boolean_to_normalized_spin,
  spin_feature_matrix,
  spin_to_boolean_qubo,
)


def test_non_tight_candidate_enumeration_covers_requested_totals():
  bases = candidate_bases(4, 7, 8)
  assert (1, 1, 2, 3) in bases
  assert (1, 1, 2, 4) in bases
  assert all(len(basis) == 4 and 7 <= sum(basis) <= 8 for basis in bases)


def test_fiber_geometry_counts_cartesian_representatives():
  first = radix_moments((1, 1, 2, 3), 7)
  second = radix_moments((1, 2, 4), 7)
  output = radix_moments((1, 2, 4, 6, 12, 24), 49)
  variable, trace, representatives = fiber_geometry(
    first, second, output, (2, 5)
  )
  assert variable > 0
  assert trace > 0
  assert representatives == 2


def test_conflict_rows_are_decoded_to_semantic_pairs():
  # For three visible bits and no auxiliaries, rows 0 and 7 are 000 and 111.
  payload = {
    "first_maximum": 1,
    "second_maximum": 1,
    "first_basis": [1],
    "second_basis": [1],
    "output_basis": [1],
    "auxiliary_bits": 0,
    "clauses": [[0, 7]],
  }
  assert conflict_incidence(payload) == {(0, 0): 1, (1, 1): 1}


def test_spin_to_boolean_conversion_preserves_energy():
  couplings = (0.25, -0.5, 0.75, -0.125, 0.375, -0.625)
  coefficients = spin_to_boolean_qubo(couplings, 3)
  rows = np.asarray(tuple(itertools.product((0, 1), repeat=3)))
  spin_features = spin_feature_matrix(rows)
  for bits, features in zip(rows, spin_features):
    expected = 1.0 + float(features @ np.asarray(couplings))
    assert abs(qubo_energy(coefficients, bits, ()) - expected) < 1e-12


def test_boolean_spin_round_trip_preserves_normalized_couplings():
  couplings = (0.25, -0.5, 0.75, -0.125, 0.375, -0.625)
  coefficients = spin_to_boolean_qubo(couplings, 3)
  recovered = boolean_to_normalized_spin(coefficients, 3)
  assert np.allclose(recovered, couplings)
