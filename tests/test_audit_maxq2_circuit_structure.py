from scripts.audit_maxq2_circuit_structure import build_report


def test_known_p19_maxq2_leaves_are_not_exposed_circuit_forests():
  report = build_report((19,))
  row = report["moduli"][0]
  assert row["certificate_count"] == 2
  assert row["forest_count"] == 0
  assert row["cycle_rank_range"][0] > 0
  assert not row["all_have_designated_internal_state"]
