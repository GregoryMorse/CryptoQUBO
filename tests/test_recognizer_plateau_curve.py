from scripts.summarize_recognizer_plateau_curve import summarize_arm


def trajectory(windows):
  return {
    "source": "test.log",
    "iteration_stop": 10,
    "clause_stop": 100,
    "first_window": {"events": 4},
    "windows": windows,
  }


def window(mean, *, capped=0, uncensored=4):
  return {
    "events": 4,
    "multi_clause_events": capped + uncensored,
    "uncensored_multi_clause_events": uncensored,
    "mean_uncensored_multi_clause_clauses": mean,
  }


def test_stable_uncensored_tail_is_a_plateau_candidate():
  arm = summarize_arm(
    "h5", trajectory([window(480), window(460), window(470)]), 3
  )
  assert arm["status"] == "plateau_candidate"
  assert arm["tail_capped_multi_clause_events"] == 0
  assert arm["tail_weighted_exact_mean"] == 470


def test_any_capped_tail_event_keeps_the_arm_right_censored():
  arm = summarize_arm(
    "h6", trajectory([window(None, capped=4, uncensored=0)]), 1
  )
  assert arm["status"] == "right_censored"
  assert arm["tail_capped_multi_clause_events"] == 4
  assert arm["tail_weighted_exact_mean"] is None
