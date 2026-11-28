from scripts.analyze_structural_clause_trajectory import (
  interpret_trajectory,
  summarize,
)


def test_uncapped_trajectory_is_reported_as_exact_not_saturated():
  records = [
    {
      "iteration": 1,
      "clauses": 12,
      "structural_batch": 12,
      "trades": ["balanced_coordinate_flip_h5"] * 12,
    },
    {
      "iteration": 2,
      "clauses": 20,
      "structural_batch": 8,
      "trades": ["balanced_coordinate_flip_h5"] * 8,
    },
  ]
  summary = summarize(records, window=2, batch_cap=4096)
  text = interpret_trajectory(summary, records)
  assert summary["overall"]["batch_cap_fraction"] == 0.0
  assert "uncensored exact counts" in text
  assert "Sustained cap hits" not in text


def test_capped_and_cycle_events_are_reported_as_censored():
  records = [
    {
      "iteration": 1,
      "clauses": 4096,
      "structural_batch": 4096,
      "trades": ["balanced_coordinate_flip_h5"] * 4096,
    },
    {
      "iteration": 2,
      "clauses": 4097,
      "structural_batch": 1,
      "trades": ["cycle"],
    },
  ]
  summary = summarize(records, window=2, batch_cap=4096)
  text = interpret_trajectory(summary, records)
  assert summary["overall"]["batch_cap_fraction"] == 0.5
  assert "right-censored lower bounds" in text
  assert "Cycle events short-circuit" in text
