from scripts.search_power_two_three_digit_hensel_lift import (
  coefficient_index,
  lifted_codebook,
  parse_indices,
  parse_selector,
  transition_tile_coefficients,
)


def test_any_selector_exposes_both_hensel_representatives():
  parent, _coefficients, target, codebook, groups = lifted_codebook(
    3, ("any", ()), (),
  )
  assert parent.modulus == 8
  assert target.modulus == 16
  assert target.n == parent.n + 3
  assert len(groups) == 8
  assert all(len(rows) == 2 for rows in groups.values())
  assert all(target.is_valid(row) for rows in groups.values() for row in rows)
  assert all(target.residues(codebook[key]) == key for key in codebook)


def test_parent_weight_lifts_preserve_candidate_semantics():
  parent, _coefficients, target, _codebook, groups = lifted_codebook(
    3, ("any", ()), (0, 4),
  )
  assert target.left_basis[0] == parent.left_basis[0] + parent.modulus
  assert target.right_basis[1] == parent.right_basis[1] + parent.modulus
  assert set(groups) == set(target.semantic_groups())


def test_cli_parsers_accept_grouped_selector_and_lift_indices():
  assert parse_selector("any") == ("any", ())
  assert parse_indices("0,3,5") == (0, 3, 5)
  assert parse_indices("") == ()


def test_transition_tile_has_only_observed_new_coordinate_topology():
  parent, _coefficients, target, _codebook, _groups = lifted_codebook(
    3, ("any", ()), (),
  )
  fixed = transition_tile_coefficients(parent, target, (0, 1, 4))
  left_width = len(parent.left_basis)
  equal_left, state, equal_right = left_width, left_width + 1, target.n - 1
  assert fixed[coefficient_index(target.n, equal_left)] == 1
  assert fixed[coefficient_index(target.n, state)] == 1
  assert fixed[coefficient_index(target.n, equal_right)] == 1
  assert fixed[coefficient_index(target.n, equal_left, equal_right)] == -2
  assert fixed[coefficient_index(target.n, state, 0)] == 2
  assert fixed[coefficient_index(target.n, state, 1)] == -2
  # Parent right coordinate 4 is shifted by the two appended left bits.
  assert fixed[coefficient_index(target.n, state, 6)] == -2
  assert fixed[coefficient_index(target.n, state, 2)] == 0
