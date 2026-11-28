from scripts.audit_lifted_parent_grammar import (
  operand_decompositions,
  operand_matches_parent,
)


def test_congruent_parent_match_uses_independent_weight_lifts():
  assert operand_matches_parent((8, 16), 3, (1, 2))
  assert operand_matches_parent((12, 22, 32), 7, (1, 4, 5))
  assert not operand_matches_parent((8, 12), 3, (1, 2))


def test_known_n64_right_radix_is_two_parents_plus_one_digit():
  parents = [
    {"modulus": 3, "leaf": "n3", "side": "left", "basis": (1, 2)},
    {"modulus": 7, "leaf": "n7", "side": "right", "basis": (1, 4, 5)},
  ]
  decompositions = operand_decompositions(
    (8, 12, 16, 19, 22, 32), parents,
  )
  assert any(
    row["addition"] == 19
    and {tuple(parent["lifted_basis"]) for parent in row["parents"]}
        == {(8, 16), (12, 22, 32)}
    for row in decompositions
  )
