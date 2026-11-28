import json
from pathlib import Path

from compiler.modular_quotient_leaf import (
  verify_modular_quotient_leaf_certificate,
)
from scripts.analyze_modular_state_anf import analyze
from scripts.analyze_modular_state_anf import state_witness_fingerprint


ROOT = Path(__file__).resolve().parents[1]
LEAVES = ROOT / "research_results" / "linear_leaf"


def _load(relative: str):
  return json.loads((LEAVES / relative).read_text(encoding="utf-8"))


def test_best_p31_one_state_leaf_is_exact_and_catalogued():
  payload = _load("state_ladder/p31_state1_min_boundary_l1.json")
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message
  coefficients = payload["result"]["coefficients"]
  assert payload["result"]["auxiliary_count"] == 6
  assert max(map(abs, coefficients)) == 495
  assert sum(value != 0 for value in coefficients) == 135

  catalog = _load("catalog.json")
  entry = next(
    item for item in catalog["entries"]
    if item["modulus"] == 31 and item["target"] == 1
  )
  assert entry["path"] == "state_ladder/p31_state1_min_boundary_l1.json"
  assert entry["maximum_coefficient"] == 495
  assert entry["state_witness_sha256"] == state_witness_fingerprint(payload)
  assert entry["state_expression"] == (
    "x0*x3 ^ x3*y1 ^ x1*x4*y1 ^ x2*x3*y2 ^ "
    "x2*y0*y1 ^ x3*y0*y2"
  )


def test_p31_anf_is_bound_to_its_exact_state_witness():
  first = _load("state_ladder/p31_state1_full_circuit_cegar.json")
  compact = _load("state_ladder/p31_state1_s1.json")
  first_anf = analyze(first)
  compact_anf = analyze(compact)
  assert state_witness_fingerprint(first) != state_witness_fingerprint(compact)
  assert first_anf["minimum_terms_at_degree"] == 5
  assert compact_anf["minimum_terms_at_degree"] == 6
  assert first_anf["expression"] != compact_anf["expression"]


def test_p31_cycle_constrains_but_does_not_define_state_as_membership():
  constraint = _load("p31_quotient_farkas_state_constraint.json")
  valid_pairs = tuple(
    (left, right) for left, right, _quotient in constraint["valid_pairs"]
  )
  allowed = set(constraint["allowed_colorings"])

  masks = []
  for relative in (
      "state_ladder/p31_state1_full_circuit_cegar.json",
      "state_ladder/p31_state1_s1.json",
      "state_ladder/p31_state1_min_boundary_l1.json",
  ):
    payload = _load(relative)
    state = {
      (left, right): bit
      for left, right, bit in payload["color_witnesses"]
    }
    mask = sum(state[pair] << index for index, pair in enumerate(valid_pairs))
    masks.append(mask)
    assert mask in allowed
    assert mask not in (0, (1 << len(valid_pairs)) - 1)
  assert masks == [22, 52, 48]
