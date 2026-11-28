#!/usr/bin/env python3
"""Compare exact and right-censored structural-recognizer trajectories."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def summarize_arm(label: str, payload: dict, tail_windows: int) -> dict:
  windows = list(payload["windows"])
  complete_size = int(payload["first_window"]["events"])
  complete = [
    window for window in windows
    if int(window["events"]) == complete_size
  ]
  tail = complete[-tail_windows:]
  multi = sum(int(window["multi_clause_events"]) for window in tail)
  uncensored = sum(
    int(window["uncensored_multi_clause_events"]) for window in tail
  )
  capped = multi - uncensored
  exact_total = sum(
    float(window.get("mean_uncensored_multi_clause_clauses") or 0.0)
    * int(window["uncensored_multi_clause_events"])
    for window in tail
  )
  exact_mean = exact_total / uncensored if uncensored else None
  exact_window_means = [
    float(window["mean_uncensored_multi_clause_clauses"])
    for window in tail
    if int(window["uncensored_multi_clause_events"]) > 0
  ]
  if capped:
    status = "right_censored"
  elif len(exact_window_means) >= 2:
    mean = sum(exact_window_means) / len(exact_window_means)
    spread = max(exact_window_means) - min(exact_window_means)
    status = (
      "plateau_candidate"
      if mean and spread / mean <= 0.10
      else "uncensored_not_stable"
    )
  else:
    status = "insufficient_uncensored_windows"
  return {
    "label": label,
    "source": payload.get("source"),
    "status": status,
    "iteration_stop": payload.get("iteration_stop"),
    "clause_stop": payload.get("clause_stop"),
    "complete_window_size": complete_size,
    "tail_complete_windows": len(tail),
    "tail_multi_clause_events": multi,
    "tail_uncensored_multi_clause_events": uncensored,
    "tail_capped_multi_clause_events": capped,
    "tail_weighted_exact_mean": exact_mean,
    "tail_exact_window_means": exact_window_means,
    "scope": (
      "A plateau_candidate is an empirical tail-window stability flag, not "
      "a convergence proof. A right_censored arm has no measured plateau."
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "trajectory", nargs="+", help="LABEL=trajectory.json"
  )
  parser.add_argument("--tail-windows", type=int, default=4)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.tail_windows < 1:
    parser.error("tail window count must be positive")
  arms = []
  for specification in args.trajectory:
    if "=" not in specification:
      parser.error("trajectory must use LABEL=path syntax")
    label, raw_path = specification.split("=", 1)
    path = Path(raw_path)
    payload = json.loads(path.read_text(encoding="utf-8"))
    arm = summarize_arm(label, payload, args.tail_windows)
    arm["trajectory"] = path.as_posix()
    arms.append(arm)
  result = {
    "format": "cryptoqubo.recognizer-plateau-curve.v1",
    "tail_windows": args.tail_windows,
    "arms": arms,
    "interpretation": (
      "Compare plateau heights only between plateau_candidate arms. "
      "Right-censored counts are lower bounds and cannot establish a floor."
    ),
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
