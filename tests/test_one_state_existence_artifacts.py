import json


def _load(path):
  with open(path, encoding="utf-8") as stream:
    return json.load(stream)


def test_complete_p17_one_state_mip_produced_an_exact_leaf():
  payload = _load(
    "research_results/linear_leaf/p17_one_state_mip_check.json"
  )
  assert payload["status"] == "sat"
  assert payload["result"]["status"] == "sat"
  assert payload["verification"] == "exact exhaustive global verification passed"


def test_degree_three_p31_catalog_labeling_fails_complete_exposure():
  payload = _load(
    "research_results/linear_leaf/p31_circuit_state_exposure_check.json"
  )
  assert payload["minimum_anf_degree_on_valid_rows"] == 3
  assert len(payload["minimum_anf_terms"]) == 18
  assert payload["result"]["status"] == "infeasible"


def test_complete_p31_one_state_mip_is_recorded_as_unknown():
  payload = _load(
    "research_results/linear_leaf/p31_one_state_mip_check.json"
  )
  assert payload["status"] == "unknown"
  assert payload["solution_count"] == 0
  assert payload["node_count"] == 321.0
