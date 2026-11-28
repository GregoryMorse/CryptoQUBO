from scripts.run_structural_aux0_exhaustion import (
  candidate_radix_pairs,
  candidate_radices,
  ground_state_geometry_radices,
  is_gap_free,
  parse_keys,
  prefix_completions,
  refined_catalog_radices,
  round_robin,
  scaled_distance,
  split_basis,
)


def test_prefix_completions_include_both_known_modulo_67_sat_radices():
  candidates = set(prefix_completions(
    67, (1, 1, 1, 3, 3, 8), width=9
  ))
  assert (1, 1, 1, 3, 3, 8, 11, 17, 22) in candidates
  assert (1, 1, 1, 3, 3, 8, 16, 17, 17) in candidates
  assert all(sum(basis) == 67 for basis in candidates)
  assert all(is_gap_free(basis) for basis in candidates)


def test_prefix_completion_count_is_stable():
  assert len(prefix_completions(
    67, (1, 1, 1, 3, 3, 8), width=9
  )) == 70
  assert len(prefix_completions(
    71, (1, 1, 1, 3, 3, 8), width=9
  )) == 89


def test_scaled_distance_is_exact_for_identical_modulus():
  basis = (1, 1, 1, 3, 3, 8, 11, 17, 22)
  assert scaled_distance(basis, basis, 67, 67) == 0


def test_split_basis_preserves_coverage_with_one_extra_variable():
  basis = (1, 1, 2, 3, 5, 10, 21)
  refinements = split_basis(basis)
  assert (1, 1, 1, 1, 3, 5, 10, 21) in refinements
  assert all(len(candidate) == len(basis) + 1 for candidate in refinements)
  assert all(sum(candidate) == sum(basis) for candidate in refinements)
  assert all(is_gap_free(candidate) for candidate in refinements)


def test_refined_catalog_radices_are_compact_complete_width_ten_bases():
  refinements = refined_catalog_radices(
    73, width=10, per_template=1
  )
  assert refinements
  assert all(len(candidate) == 10 for candidate in refinements)
  assert all(sum(candidate) == 73 for candidate in refinements)
  assert all(is_gap_free(candidate) for candidate in refinements)


def test_candidates_are_unique_gap_free_complement_radices():
  candidates = candidate_radices(
    71, width=9, nearest_per_template=2, limit=100
  )
  assert len(candidates) == len(set(candidates))
  assert all(len(basis) == 9 for basis in candidates)
  assert all(sum(basis) == 71 for basis in candidates)
  assert all(is_gap_free(basis) for basis in candidates)


def test_explicit_keys_preserve_order_and_normalize_targets():
  keys = parse_keys("71:1,81:84,81:9")
  assert [(key.modulus, key.target) for key in keys] == [
    (71, 1), (81, 3), (81, 9),
  ]


def test_round_robin_gives_every_key_an_early_slot():
  assert round_robin(((1, 2, 3), (10, 20), (100,))) == [
    1, 10, 100, 2, 20, 3,
  ]


def test_asymmetric_pairs_are_unique_up_to_operand_swap():
  radices = (
    (1, 1, 2, 4),
    (1, 1, 3, 3),
    (1, 2, 2, 3),
  )
  pairs = candidate_radix_pairs(
    radices, asymmetric_neighbors=1, asymmetric_only=True
  )
  assert pairs
  assert all(left != right for left, right in pairs)
  assert len(pairs) == len({
    tuple(sorted((left, right))) for left, right in pairs
  })


def test_symmetric_and_asymmetric_pair_modes_compose():
  radices = (
    (1, 1, 2, 4),
    (1, 1, 3, 3),
  )
  pairs = candidate_radix_pairs(radices, asymmetric_neighbors=1)
  assert ((1, 1, 2, 4), (1, 1, 2, 4)) in pairs
  assert ((1, 1, 3, 3), (1, 1, 3, 3)) in pairs
  assert len([pair for pair in pairs if pair[0] != pair[1]]) == 1


def test_ground_state_geometry_finds_the_best_modulo_71_reinterpretations():
  ranked = ground_state_geometry_radices(
    71, target=1, width=9, per_source=4
  )
  expected = {
    (1, 1, 1, 3, 3, 7, 12, 15, 28),
    (1, 1, 1, 3, 4, 7, 9, 21, 24),
    (1, 1, 1, 3, 5, 5, 15, 15, 25),
    (1, 1, 1, 4, 4, 7, 8, 21, 24),
  }
  assert expected <= set(ranked)
