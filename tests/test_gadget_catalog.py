import json

from sat_qubo.gadget_catalog import GADGET_CATALOG
from scripts.generate_qubo_gadget_catalog import payload, summary


def test_every_catalog_gadget_is_exhaustively_exact():
  for gadget in GADGET_CATALOG:
    audit = gadget.audit()
    assert audit["positive_gap"] >= 1
    assert audit["zero_rows"] >= 1


def test_key_coefficient_two_composition_gadgets_are_present():
  by_id = {gadget.identifier: gadget for gadget in GADGET_CATALOG}
  expected = {
    "equality", "and_duplicate_q2", "and_complemented_dual_q1",
    "majority_duplicate_q2", "full_adder_duplicate_carry_q2",
    "product_full_adder_q2",
  }
  assert expected <= set(by_id)
  for identifier in expected:
    assert by_id[identifier].audit()["max_abs_coefficient"] <= 2


def test_generated_payload_is_json_serializable_and_skimmable():
  data = payload()
  json.dumps(data)
  rendered = summary(data)
  assert "id=majority_duplicate_q2" in rendered
  assert "id=product_full_adder_q2" in rendered
  direct_and = next(row for row in data["entries"] if row["id"] == "and_direct")
  assert direct_and["fixed_relation_min_maxQ"] == 3
  assert direct_and["fixed_relation_min_maxQ_proven"] is True
