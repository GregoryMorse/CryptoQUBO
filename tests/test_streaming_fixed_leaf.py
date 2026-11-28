import numpy as np

from scripts.polish_streaming_fixed_leaf import (
  common_denominator_candidates, features, rational_integer_candidate,
  score, separate, side_residues,
)


def test_feature_order_matches_legacy_qubo():
  bits, matrix = features([0, 1, 2, 3], 2)
  assert matrix.tolist() == [[0, 0, 0, 1], [1, 0, 0, 1], [0, 1, 0, 1], [1, 1, 1, 1]]
  assert bits.tolist() == [[0, 0], [1, 0], [0, 1], [1, 1]]


def test_exact_streaming_audit_checks_gap_and_semantic_coverage():
  residues = side_residues((1,), 2)
  # (1-x)+(1-y) is zero exactly at xy=1 (mod 2).
  bad, audit = separate((-1, -1, 0, 2), residues, residues, 2, 1, exact=True, chunk=1)
  assert bad == []
  assert audit['status'] == 'verified'
  assert audit['covered_semantics'] == 1
  assert audit['minimum_invalid_energy'] == 1
  bad, audit = separate((0, 0, 0, 0), residues, residues, 2, 1, exact=True)
  assert bad
  assert audit['status'] == 'violated'
  bad, audit = separate((0, 0, 0, 1), residues, residues, 2, 1, exact=True)
  assert bad == []
  assert audit['status'] == 'missing_semantics'


def test_integer_recovery_is_only_a_candidate_not_a_certificate():
  assert rational_integer_candidate([0.5, -1.5, 1.0]) == (1, -3, 2)
  assert rational_integer_candidate([0.5, -1.5, 1.0], maximum=2) is None
  assert score((2, 0, -1)) == (2, 2, 3)


def test_chunked_exact_audit_matches_whole_cube():
  left = side_residues((1, 1), 3)
  right = side_residues((1, 2), 3)
  q = tuple(range(11))
  assert separate(q, left, right, 3, 1, exact=True, chunk=3) == separate(q, left, right, 3, 1, exact=True, chunk=16)


def test_common_denominator_recovers_noisy_halves_with_exact_zero_constraints():
  _, zeros = features([3], 2)
  candidates = common_denominator_candidates(
    [-0.5 + 1e-8, -0.5 - 1e-8, 1e-8, 1.0 - 1e-8], zeros,
    maximum=4, denominator_limit=4)
  assert (-1, -1, 0, 2) in list(candidates)


def test_integer_neighborhood_intersects_explicit_coefficient_cap():
  from scripts.recover_streaming_lp_leaf import neighborhood_bounds
  lower, upper = neighborhood_bounds([-.5, 1.5], 2, 2, 4)
  assert lower.tolist() == [-3, 1]
  assert upper.tolist() == [1, 4]
