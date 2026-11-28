import json


def _load(path):
  with open(path, encoding="utf-8") as stream:
    return json.load(stream)


def test_p17_sparse_circuit_sample_is_a_sat_positive_control():
  payload = _load(
    "research_results/linear_leaf/circuit_intersection_p17_pilot.json"
  )
  assert payload["modulus"] == 17
  assert payload["distinct_circuits"] == 4
  assert payload["intersection_status"] == "sat"


def test_p31_recovered_unit_circuit_catalog_remains_jointly_sat():
  payload = _load(
    "research_results/linear_leaf/p31_refinement_unit_circuits.json"
  )
  assert payload["modulus"] == 31
  assert payload["distinct_circuits"] == 7
  assert payload["intersection_status"] == "sat"
  populations = sorted(
    (circuit["support_rows"], circuit["forbidden_count"])
    for circuit in payload["circuits"]
  )
  assert populations == (
    [(12, 22)] * 3 + [(16, 52)] * 3 + [(22, 144)]
  )
  assert all(circuit["zero_moments_verified"] for circuit in payload["circuits"])
