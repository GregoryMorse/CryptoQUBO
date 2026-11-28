from scripts.construct_minimum_modular_feasibility_tree import (
  canonical_pair,
  compact_origins,
  congruent_parent_lifts,
  euler_phi,
  node_from_certificate,
  operand_information_width,
  operand_pool,
  pair_candidates,
  pair_id,
  pair_orbit_key,
  root_node,
  retained_resume_records,
)


def test_unit_interface_information_width_handles_composites():
  assert euler_phi(18) == 6
  assert operand_information_width(18) == 3
  assert operand_information_width(17) == 5
  assert operand_information_width(128) == 7


def test_pair_identity_discards_ancestry_and_coordinate_order():
  left, right = canonical_pair((3, 1, 1), (2, 1, 2))
  assert (left, right) == ((1, 1, 3), (1, 2, 2))
  assert pair_id(5, left, right) == pair_id(
    5, *canonical_pair((2, 2, 1), (1, 3, 1))
  )
  assert pair_orbit_key(5, (1, 1, 2), (1, 2, 2)) == pair_orbit_key(
    5, (2, 2, 4), (3, 1, 1),
  )


def test_modulus_three_pool_factorizes_all_origins():
  root = root_node("general")
  generated = operand_pool({2: [root]}, 3)
  assert set(generated) == {(1, 1), (1, 2)}
  assert len(generated[(1, 1)]) == 2  # left and right root roles
  assert len(pair_candidates(generated, 4, 3)) == 3


def test_operand_pool_retains_a_parent_that_already_covers_target_units():
  node = {
    "id": "parent", "left_basis": [1, 2, 4],
    "right_basis": [1, 2],
  }
  generated = operand_pool({4: [node]}, 8)
  # (1,2,4) already covers every odd residue modulo 8 and must be usable
  # unchanged, while (1,2) needs a new coordinate.
  assert (1, 2, 4) in generated
  assert ("parent", 4, "left", 0) in generated[(1, 2, 4)]
  assert (1, 2) not in generated


def test_two_parent_pool_exhausts_optional_digit_compositions():
  root = root_node("general")
  generated = operand_pool(
    {2: [root]}, 4, maximum_parent_radices=2, maximum_width=3,
  )
  assert (1, 1, 1) in generated
  pair_origins = [
    origin for origin in generated[(1, 1, 1)]
    if origin[0] == "pair"
  ]
  assert pair_origins
  assert all(origin[3] == 1 for origin in pair_origins)
  compact = compact_origins(pair_origins)
  assert all(row["composition"] == "two-parent" for row in compact)
  assert all(
    parent["composition"] == "stored-parent"
    for row in compact for parent in row["parents"]
  )


def test_two_parent_pool_respects_candidate_width_ceiling():
  root = root_node("general")
  generated = operand_pool(
    {2: [root]}, 4, maximum_parent_radices=2, maximum_width=2,
  )
  assert (1, 1, 1) not in generated


def test_congruent_parent_lifts_are_canonical_and_exhaustive():
  assert set(congruent_parent_lifts((1, 1), 3, 8)) == {
    (1, 1), (1, 4), (1, 7), (4, 4), (4, 7), (7, 7),
  }


def test_weight_lift_provenance_survives_optional_extension():
  node = {
    "id": "parent", "left_basis": [1, 2], "right_basis": [1, 2],
  }
  generated = operand_pool(
    {3: [node]}, 8, maximum_width=3, lift_parent_weights=True,
  )
  assert (1, 2, 5) in generated
  rows = compact_origins(generated[(1, 2, 5)])
  assert any(
    row["composition"] == "one-parent"
    and row["parent"]["composition"] == "weight-lifted-parent"
    and sorted((*row["parent"]["lifted_basis"], row["addition"]))
        == [1, 2, 5]
    for row in rows
  )


def test_gap_tolerant_resume_preserves_layers_after_missing_modulus():
  records = [
    {"modulus": 82, "status": "complete"},
    {"modulus": 83, "status": "missing"},
    {"modulus": 84, "status": "complete"},
  ]
  assert retained_resume_records(records, stop_on_missing=False) == records
  assert retained_resume_records(
    records[:2], stop_on_missing=True,
  ) == records[:1]
  assert retained_resume_records(
    records, stop_on_missing=False, restart_at_modulus=83,
  ) == records[:1]


def test_node_keeps_one_state_and_factorized_origins():
  root = root_node("general")
  generated = operand_pool({2: [root]}, 3)
  certificate = root_node("general")
  certificate.update({
    "modulus": 3,
    "left_basis": [1, 1],
    "right_basis": [1, 1],
  })
  # A real n=3 certificate is used to avoid fabricating coefficients.
  from scripts.construct_leaf_gap_tree import one_shot_grouped_certificate
  certificate, _report = one_shot_grouped_certificate(
    3, (1, 1), (1, 1), coefficient_bound=None,
    timeout=5, threads=1,
  )
  node = node_from_certificate(certificate, generated)
  assert node["id"] == pair_id(3, (1, 1), (1, 1))
  assert node["left_radix"] == node["right_radix"]
  assert "left_origins" not in node
  assert "right_origins" not in node
