from scripts.optimize_crt_adapter_unit_gauges import (
  _catalog_candidate_entries,
  optimize_case,
  optimize_grouped_case,
)
from scripts.probe_compact_crt_assembly import _catalog_overlay, DEFAULT_OVERLAY


def test_unit_gauge_optimizer_never_worsens_small_control():
  with _catalog_overlay(DEFAULT_OVERLAY):
    result = optimize_case(4, 13 * 13, (2, 3, 5, 11))
  assert result["optimized_maxQ"] <= result["baseline_maxQ"]
  assert result["predicted_maxQ"] == result["optimized_maxQ"]
  assert set(map(int, result["selected_units"])) == {2, 3, 5, 11}


def test_full_catalog_pool_exposes_adapter_distinct_radices():
  candidates = _catalog_candidate_entries(DEFAULT_OVERLAY)
  assert len(candidates[5]) > 1
  with _catalog_overlay(DEFAULT_OVERLAY):
    result = optimize_case(
      3, 5 * 7, (2, 3, 5, 7), candidate_entries=candidates
    )
  assert result["candidate_counts"]["5"] > 4
  assert result["optimized_maxQ"] <= result["baseline_maxQ"]


def test_joint_group_and_radix_optimizer_builds_its_predicted_qubo():
  candidates = _catalog_candidate_entries(DEFAULT_OVERLAY)
  with _catalog_overlay(DEFAULT_OVERLAY):
    result = optimize_grouped_case(
      3, 5 * 7, (2, 3, 5, 7), 2, candidate_entries=candidates
    )
  assert result["optimized_maxQ"] == result["predicted_maxQ"]
  assert result["replica_variables"] == 2 * 3
  assert sorted(map(len, result["partition"])) in ([1, 3], [2, 2])
