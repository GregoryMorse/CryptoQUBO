from scripts.audit_uniform_complement_codebooks import audit


def test_all_complement_canonical_rules_have_exact_p37_trades():
  result = audit(37)
  assert result["ordered_policy_pairs"] == 25
  assert result["all_policies_exactly_excluded"]
  expected_zero = {(3, 25), (12, 34), (7, 16), (16, 7)}
  expected_invalid = {(3, 34), (12, 25), (7, 7), (16, 16)}
  for record in result["records"]:
    assert record["trade_kind"] == "cancelling_two_cycles"
    assert {
      tuple(semantic) for semantic in record["trade"]["zero_semantics"]
    } == expected_zero
    assert {
      tuple(semantic) for semantic in record["trade"]["invalid_semantics"]
    } == expected_invalid
