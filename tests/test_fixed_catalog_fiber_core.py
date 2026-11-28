import json


def _load(path):
  with open(path, encoding="utf-8") as stream:
    return json.load(stream)


def test_p31_fixed_catalog_fiber_is_excluded_by_one_exact_conflict():
  payload = _load(
    "research_results/linear_leaf/p31_fixed_catalog_fiber_unsat_core.json"
  )
  assert payload["modulus"] == 31
  assert payload["fixed_labels"] and len(payload["fixed_labels"]) == 21
  assert payload["free_labels"] == 9
  assert payload["excluded_completions"] == 512
  assert payload["core_size"] == 1
  assert payload["core_conflict_indices"] == [321]
  witness = payload["exact_farkas_witnesses"][0]
  assert witness["zero_moments_verified"] is True
  assert witness["contradiction_rhs"] == -17
  assert len(witness["upper_lifted_rows"]) == 15
  assert len(witness["lower_lifted_rows"]) == 16
  assert set(witness["weights"]) == {-2, -1, 1, 2}


def test_p31_fixed_catalog_refinement_reports_sat_master_unsat():
  payload = _load(
    "research_results/linear_leaf/state_ladder/"
    "p31_fixed_catalog_fiber_exact.json"
  )
  assert payload["refinement_status"] == "scaffold-unsat"
  assert payload["refinement_checks"] == 0


def test_normalized_margin_p17_control_recovers_exact_leaf():
  payload = _load(
    "research_results/linear_leaf/p17_one_state_mip_normalized_margin.json"
  )
  assert payload["objective"] == "normalized-margin"
  assert payload["achieved_margin"] > 0
  assert payload["status"] == "sat"
  assert payload["result"]["status"] == "sat"
  assert payload["verification"] == "exact exhaustive global verification passed"
