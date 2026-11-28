import json

from compiler.atom_qubo import qubo_features
from compiler.modular_quotient_leaf import (
  modular_quotient_leaf_sparse_qubo,
  verify_modular_quotient_leaf_certificate,
)


def test_rejects_non_sat_record():
  valid, message = verify_modular_quotient_leaf_certificate({
    "format": "cryptoqubo.modular-quotient-leaf.v1",
    "result": {"status": "infeasible", "coefficients": None},
  })
  assert not valid
  assert "SAT" in message


def test_saved_p17_certificate_is_globally_exact():
  with open(
      "research_results/linear_leaf/p17_both.json", encoding="utf-8"
  ) as stream:
    payload = json.load(stream)
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message


def test_saved_single_state_certificate_is_globally_exact():
  with open(
      "research_results/linear_leaf/state_ladder/p13_state1.json",
      encoding="utf-8",
  ) as stream:
    payload = json.load(stream)
  assert payload["state_bits"] == 1
  assert payload["auxiliary_variables"] == 5
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message


def test_p31_quotient_only_has_exact_twelve_row_farkas_obstruction():
  with open(
      "research_results/linear_leaf/p31_quotient_farkas_sparse.json",
      encoding="utf-8",
  ) as stream:
    payload = json.load(stream)
  assert payload["support_rows"] == 12
  assert payload["upper_rows"] == payload["lower_rows"] == 6
  assert payload["contradiction_rhs"] == -6
  width = payload["residue_bits"]
  moments = None
  rhs = 0
  for row in payload["rows"]:
    bits = tuple((row["x"] >> bit) & 1 for bit in range(width))
    bits += tuple((row["y"] >> bit) & 1 for bit in range(width))
    bits += tuple(row["q_bits"])
    features = qubo_features(bits)
    if moments is None:
      moments = [0] * len(features)
    for index, feature in enumerate(features):
      moments[index] += row["weight"] * feature
    rhs += row["weight"] * row["rhs"]
    assert row["valid_relation"] == (row["kind"] == "upper")
  assert moments is not None and not any(moments)
  assert rhs == -6


def test_p31_sparse_circuit_state_constraint_is_not_affine():
  with open(
      "research_results/linear_leaf/"
      "p31_quotient_farkas_state_constraint.json",
      encoding="utf-8",
  ) as stream:
    payload = json.load(stream)
  assert payload["forbidden_count"] == 22
  assert payload["allowed_count"] == 42
  assert payload["complement_closed"] is True
  assert payload["affine_solution_set"] is False
  # A nonempty affine solution set over F_2 always has power-of-two size.
  allowed = payload["allowed_count"]
  assert allowed & (allowed - 1)


def test_visible_monomial_witness_is_reconstructed_exactly():
  with open(
      "research_results/linear_leaf/monomial/p13_q_x0y1.json",
      encoding="utf-8",
  ) as stream:
    payload = json.load(stream)
  # The original search script records this column as a cross-product.  The
  # general monomial scanner records the same witness with an explicit state
  # expression; both representations must reconstruct the identical fiber.
  payload["witness"] = "visible_monomial"
  payload["state_bits"] = 1
  payload["state_expression"] = "x0*y1"
  payload["correction_products"] = []
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message


def test_visible_quadratic_rejects_malformed_expression():
  with open(
      "research_results/linear_leaf/monomial/p13_q_x0y1.json",
      encoding="utf-8",
  ) as stream:
    payload = json.load(stream)
  payload["witness"] = "visible_quadratic"
  payload["state_expression"] = "x0+q0"
  payload["correction_products"] = []
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert not valid
  assert "expression" in message


def test_saved_structural_state_catalog_winners_are_globally_exact():
  paths = (
    "research_results/linear_leaf/quadratic_anf/p17/"
    "x0_y2__xor__y1_y2.json",
    "research_results/linear_leaf/monomial/p19/x1_y3.json",
    "research_results/linear_leaf/monomial/p23/x1_y2.json",
    "research_results/linear_leaf/quadratic_anf/p29_factored/"
    "x0_x3__xor__x3_y3.json",
  )
  for path in paths:
    with open(path, encoding="utf-8") as stream:
      payload = json.load(stream)
    valid, message = verify_modular_quotient_leaf_certificate(payload)
    assert valid, f"{path}: {message}"


def test_saved_linear_pair_certificate_builds_sparse_qubo():
  with open(
      "research_results/linear_leaf/p17_linear_pair.json", encoding="utf-8"
  ) as stream:
    payload = json.load(stream)
  qubo = modular_quotient_leaf_sparse_qubo(payload, prefix="p17")
  assert len(qubo.variables) == 16
  valid = {name: 0 for name in qubo.variables}
  valid["p17_x0"] = 1
  valid["p17_y0"] = 1
  assert qubo.energy(valid) == 0
  invalid = dict(valid)
  invalid["p17_y0"] = 0
  invalid["p17_y1"] = 1
  assert qubo.energy(invalid) > 0
