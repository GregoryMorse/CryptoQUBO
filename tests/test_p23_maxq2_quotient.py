from __future__ import annotations

from scripts.scan_p23_maxq2_quotient import (
  checkpoint_index,
  interleaved_order,
  pair_identity,
  retry_resolution_payload,
  summary_payload,
)


def _rows(count: int = 24):
  return [
    {
      "identity": f"row-{index}",
      "g2_rank": index + 1,
      "left_basis": (1, 2, 3, 4, index + 5),
      "right_basis": (1, 2, 3, 4, index + 6),
    }
    for index in range(count)
  ]


def test_interleaving_is_complete_unique_and_prioritized():
  ordered = interleaved_order(_rows(), strata=4, priority_slots=3)
  assert len(ordered) == 24
  assert {row["identity"] for row in ordered} == {
    f"row-{index}" for index in range(24)
  }
  assert [row["order_index"] for row in ordered] == list(range(24))
  assert [row["g2_rank"] for row in ordered[:4]] == [1, 2, 3, 7]


def test_pair_identity_uses_exact_pair_symmetries():
  modulus = 23
  left = (1, 2, 3, 7, 10)
  right = (5, 6, 9, 10, 16)
  expected = pair_identity(left, right)
  for unit in range(1, modulus):
    inverse = pow(unit, -1, modulus)
    scaled_left = tuple(unit * value % modulus for value in left)
    scaled_right = tuple(inverse * value % modulus for value in right)
    assert pair_identity(scaled_left, scaled_right) == expected
    assert pair_identity(scaled_right, scaled_left) == expected


def test_checkpoint_and_summary_keep_timeouts_unknown():
  records = [
    {"identity": "a", "status": "relaxation_unsat", "seconds": 0.1},
    {"identity": "b", "status": "bounded_unsat", "seconds": 0.2},
    {"identity": "c", "status": "timeout", "seconds": 1.0},
  ]
  assert len(checkpoint_index(records)) == 3
  summary = summary_payload(
    records, shortlist_total=10, session_seconds=2.0, session_processed=2,
    full_total=100,
  )
  assert summary["processed_unique"] == 3
  assert summary["exact_decisions"] == 2
  assert summary["unknown"] == 1
  assert summary["shortlist_coverage_fraction"] == 0.3
  assert summary["full_quotient_coverage_fraction"] == 0.03
  assert summary["extrapolated_shortlist_remaining_seconds_at_session_rate"] == 7.0
  assert summary["extrapolated_full_quotient_remaining_seconds_at_session_rate"] == 97.0


def test_checkpoint_exact_retry_can_resolve_unknown():
  records = [
    {"identity": "a", "status": "timeout"},
    {"identity": "a", "status": "bounded_unsat"},
  ]
  assert checkpoint_index(records)["a"]["status"] == "bounded_unsat"
  retry = retry_resolution_payload(records)
  assert retry["resolution_count"] == 1
  assert retry["resolutions"][0]["prior_status"] == "timeout"
  assert retry["resolutions"][0]["resolved_status"] == "bounded_unsat"


def test_summary_only_uses_aggregate_solver_time_for_extrapolation():
  records = [
    {"identity": "a", "status": "relaxation_unsat", "seconds": 0.25},
    {"identity": "b", "status": "bounded_unsat", "seconds": 0.75},
  ]
  summary = summary_payload(
    records, shortlist_total=4, session_seconds=0.0, session_processed=0,
    full_total=10,
  )
  assert summary["session"]["throughput_pairs_per_second"] == 2.0
  assert summary["session"]["throughput_source"] == "aggregate-recorded-solver-seconds"
  assert summary["extrapolated_shortlist_remaining_seconds_at_session_rate"] == 1.0
  assert summary["extrapolated_full_quotient_remaining_seconds_at_session_rate"] == 4.0
