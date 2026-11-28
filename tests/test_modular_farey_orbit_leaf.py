import json
from pathlib import Path

from compiler.global_exposure_qubo import FixedWitnessQubo, verify_fixed_witness_qubo
from scripts.search_modular_farey_orbit_leaf import (
  build_problem,
  farey_orbit_state,
)
from scripts.scan_modular_tangent_boundaries import tangent_ratio


ROOT = Path(__file__).resolve().parents[1]
LADDER = ROOT / "research_results" / "linear_leaf" / "state_ladder"


def test_farey_involutions_preserve_target_one_rows_and_toggle_orbit_signs():
  modulus = 13
  for left in range(1, modulus):
    right = pow(left, -1, modulus)
    quotient = (left * right - 1) // modulus
    state = farey_orbit_state(modulus, left, right)

    swapped = (right, left, quotient)
    complemented = (
      modulus - left,
      modulus - right,
      modulus - left - right + quotient,
    )
    for new_left, new_right, new_quotient in (swapped, complemented):
      assert new_left * new_right - modulus * new_quotient == 1

    swapped_state = farey_orbit_state(modulus, *swapped[:2])
    complemented_state = farey_orbit_state(modulus, *complemented[:2])
    if left != right:
      assert swapped_state[0] == 1 - state[0]
    assert swapped_state[1] == state[1]
    if left + right != modulus:
      assert complemented_state[1] == 1 - state[1]
    if left != right:
      assert complemented_state[0] == 1 - state[0]


def test_problem_uses_quotient_plus_two_fixed_state_columns():
  problem = build_problem(13)
  assert problem["input_count"] == 8
  assert len(problem["columns"]) == len(problem["quotient_weights"]) + 2
  assert sum(problem["predicate"]) == 12
  assert sum(problem["care"]) == 13 * 13


def test_tangent_boundary_is_zero_at_its_determinant_one_point():
  modulus = 19
  for left in range(1, modulus):
    right = pow(left, -1, modulus)
    quotient = (left * right - 1) // modulus
    bias, x_weight, y_weight, q_weight = tangent_ratio(modulus, left)
    assert (
      bias + x_weight * left + y_weight * right + q_weight * quotient
    ) == 0


def test_farey_orbit_coordinates_have_one_exact_positive_control():
  statuses = {}
  for modulus in (13, 17, 19, 23):
    payload = json.loads(
      (LADDER / f"p{modulus}_farey_orbit_state2.json").read_text()
    )
    statuses[modulus] = payload["result"]["status"]
  assert statuses == {13: "infeasible", 17: "infeasible", 19: "sat", 23: "infeasible"}

  payload = json.loads((LADDER / "p19_farey_orbit_state2.json").read_text())
  problem = build_problem(19)
  result = FixedWitnessQubo(**payload["result"])
  valid, message = verify_fixed_witness_qubo(
    problem["predicate"], result, care_mask=problem["care"]
  )
  assert valid, message
  assert max(map(abs, result.coefficients)) == 11948


def test_every_p13_determinant_tangent_ray_is_exactly_infeasible():
  path = (
    ROOT / "research_results" / "linear_leaf" / "tangent_boundaries"
    / "p13_channels2_scan.json"
  )
  payload = json.loads(path.read_text())
  assert len(payload["records"]) == 12
  assert payload["structured_sat"] == []
  assert {record["status"] for record in payload["records"]} == {"infeasible"}


def test_known_boundary_ray_bank_does_not_transfer_to_p29_or_p31():
  path = (
    ROOT / "research_results" / "linear_leaf" / "ray_bank"
    / "p29_p31_channels2.json"
  )
  payload = json.loads(path.read_text())
  assert len(payload["records"]) == 8
  assert payload["structured_sat"] == []
  assert {record["modulus"] for record in payload["records"]} == {29, 31}
  assert {record["status"] for record in payload["records"]} == {"infeasible"}
  assert {record["node_count"] for record in payload["records"]} == {1.0}
