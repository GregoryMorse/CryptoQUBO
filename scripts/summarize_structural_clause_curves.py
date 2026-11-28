#!/usr/bin/env python3
"""Combine windowed structural trajectories without hiding censoring."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "--run", action="append", required=True, metavar="LABEL=TRAJECTORY"
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  records = []
  for specification in args.run:
    label, separator, raw_path = specification.partition("=")
    if not separator or not label or not raw_path:
      raise ValueError("each --run must be LABEL=TRAJECTORY")
    path = Path(raw_path)
    payload = json.loads(path.read_text(encoding="utf-8"))
    windows = payload["windows"]
    first = windows[0]
    last = windows[-1]
    full_window_events = max(window["events"] for window in windows)
    complete_windows = [
      window for window in windows
      if window["events"] == full_window_events
    ]
    last_complete = complete_windows[-1]
    records.append({
      "label": label,
      "source": path.as_posix(),
      "event_count": payload["event_count"],
      "iteration_start": payload["iteration_start"],
      "iteration_stop": payload["iteration_stop"],
      "clause_start": payload["clause_start"],
      "clause_stop": payload["clause_stop"],
      "first_window_mean_clauses_per_event": (
        first["mean_clauses_per_event"]
      ),
      "last_window_mean_clauses_per_event": last["mean_clauses_per_event"],
      "last_window_events": last["events"],
      "last_complete_window_iteration_start": (
        last_complete["iteration_start"]
      ),
      "last_complete_window_iteration_stop": last_complete["iteration_stop"],
      "last_complete_window_mean_clauses_per_event": (
        last_complete["mean_clauses_per_event"]
      ),
      "first_window_batch_cap_fraction": first["batch_cap_fraction"],
      "last_window_batch_cap_fraction": last["batch_cap_fraction"],
      "supply_censored_fraction": payload["overall"].get(
        "supply_censored_fraction"
      ),
      "window_curve": [
        {
          "iteration_start": window["iteration_start"],
          "iteration_stop": window["iteration_stop"],
          "mean_clauses_per_event": window["mean_clauses_per_event"],
          "batch_cap_fraction": window["batch_cap_fraction"],
          "supply_censored_fraction": window.get(
            "supply_censored_fraction"
          ),
        }
        for window in windows
      ],
    })
  completely_censored = all(
    record["supply_censored_fraction"] == 1.0 for record in records
  )
  result = {
    "format": "cryptoqubo.structural-clause-curves.v1",
    "runs": records,
    "all_runs_completely_supply_censored": completely_censored,
    "interpretation": (
      "Every event is either capped or priority-short-circuited. The observed "
      "clause-yield curves are lower bounds and cannot distinguish decay, "
      "flat residual supply, or growth in the uncensored obstruction count."
      if completely_censored else
      "At least one trajectory contains uncensored supply observations; its "
      "window curve may be inspected separately without generalizing across "
      "the censored runs."
    ),
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
