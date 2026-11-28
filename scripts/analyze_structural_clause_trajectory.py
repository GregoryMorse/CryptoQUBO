#!/usr/bin/env python3
"""Summarize structural-clause batch saturation from a JSON-lines log."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path


def summarize(records, window: int, batch_cap: int) -> dict:
  if not records:
    raise ValueError("log contains no structural-batch events")

  def block(items):
    batches = [int(item["structural_batch"]) for item in items]
    multi_clause_batches = [value for value in batches if value > 1]
    uncensored_multi_clause_batches = [
      value for value in multi_clause_batches if value < batch_cap
    ]
    priority_short_circuits = sum(
      "cycle" in item.get("trades", ()) for item in items
    )
    supply_censored = sum(
      int(item["structural_batch"]) == batch_cap
      or "cycle" in item.get("trades", ())
      for item in items
    )
    kinds = Counter(
      kind for item in items for kind in item.get("trades", ())
    )
    learned = sum(batches)
    result = {
      "events": len(items),
      "learned_clauses": learned,
      "mean_clauses_per_event": learned / len(items),
      "batch_cap_fraction": sum(value == batch_cap for value in batches)
      / len(batches),
      "multi_clause_events": len(multi_clause_batches),
      "mean_multi_clause_clauses": (
        sum(multi_clause_batches) / len(multi_clause_batches)
        if multi_clause_batches else None
      ),
      "uncensored_multi_clause_events": len(
        uncensored_multi_clause_batches
      ),
      "mean_uncensored_multi_clause_clauses": (
        sum(uncensored_multi_clause_batches)
        / len(uncensored_multi_clause_batches)
        if uncensored_multi_clause_batches else None
      ),
      "priority_short_circuit_events": priority_short_circuits,
      "supply_censored_events": supply_censored,
      "supply_censored_fraction": supply_censored / len(items),
      "multi_clause_cap_fraction": (
        sum(value == batch_cap for value in multi_clause_batches)
        / len(multi_clause_batches) if multi_clause_batches else None
      ),
      "kind_counts": dict(sorted(kinds.items())),
    }
    measured = [
      float(item["iteration_seconds"])
      for item in items if "iteration_seconds" in item
    ]
    if measured:
      result["timed_events"] = len(measured)
      result["mean_iteration_seconds"] = sum(measured) / len(measured)
      result["maximum_iteration_seconds"] = max(measured)
      for label, selected in (
          ("multi_clause", [
            float(item["iteration_seconds"])
            for item in items
            if "iteration_seconds" in item
            and int(item["structural_batch"]) > 1
          ]),
          ("single_clause", [
            float(item["iteration_seconds"])
            for item in items
            if "iteration_seconds" in item
            and int(item["structural_batch"]) == 1
          ]),
      ):
        if selected:
          result[f"{label}_timed_events"] = len(selected)
          result[f"mean_{label}_iteration_seconds"] = (
            sum(selected) / len(selected)
          )
    for field in ("master_seconds", "structural_scan_seconds"):
      values = [float(item[field]) for item in items if field in item]
      if values:
        result[f"{field}_events"] = len(values)
        result[f"mean_{field}"] = sum(values) / len(values)
        result[f"maximum_{field}"] = max(values)
    return result

  windows = []
  for start in range(0, len(records), window):
    items = records[start:start + window]
    summary = block(items)
    summary.update({
      "event_start": start,
      "event_stop": start + len(items),
      "iteration_start": int(items[0]["iteration"]),
      "iteration_stop": int(items[-1]["iteration"]),
    })
    windows.append(summary)
  return {
    "event_count": len(records),
    "iteration_start": int(records[0]["iteration"]),
    "iteration_stop": int(records[-1]["iteration"]),
    "clause_start": int(records[0]["clauses"])
    - int(records[0]["structural_batch"]),
    "clause_stop": int(records[-1]["clauses"]),
    "batch_cap": batch_cap,
    "overall": block(records),
    "first_window": block(records[:window]),
    "last_window": block(records[-window:]),
    "windows": windows,
    "batch_size_histogram": dict(sorted(Counter(
      int(item["structural_batch"]) for item in records
    ).items())),
  }


def interpret_trajectory(summary, records) -> str:
  """Describe censoring without contradicting the recorded cap statistics."""
  overall = summary["overall"]
  if overall["batch_cap_fraction"] > 0:
    result = (
      "Batch-cap events are right-censored lower bounds. Sustained cap hits "
      f"show that the recognizer finds at least {summary['batch_cap']} new "
      "exact clauses "
      "on those candidates, which is evidence against observed near-term "
      "supply exhaustion but not proof that SAT closure is impossible."
    )
  else:
    result = (
      f"No multi-clause structural event reached the {summary['batch_cap']} "
      "batch cap, "
      "so those event "
      "yields are uncensored exact counts for the enumerated families. Their "
      "window trajectory may measure residual-supply decay or a positive "
      "plateau, but does not by itself prove SAT closure or impossibility."
    )
  if overall["priority_short_circuit_events"]:
    result += (
      " Cycle events short-circuit before the larger families are scanned; "
      "their single-clause yields remain supply-censored and cannot measure "
      "the total residual obstruction count."
    )
  result += (
    " Per-event latency is summarized for the instrumented records."
    if any("iteration_seconds" in item for item in records)
    else " The log has no per-event timestamps, so this artifact does not "
         "infer latency convergence."
  )
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("log", type=Path)
  parser.add_argument("--window", type=int, default=64)
  parser.add_argument("--batch-cap", type=int, default=8)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.window < 1 or args.batch_cap < 1:
    raise ValueError("window and batch cap must be positive")
  records = []
  terminal = None
  for line in args.log.read_text(encoding="utf-8").splitlines():
    if not line.startswith("{"):
      continue
    try:
      payload = json.loads(line)
    except json.JSONDecodeError:
      # Solver startup diagnostics may use Python's repr for dictionaries.
      # They are not trajectory records and must not make an otherwise valid
      # JSON-lines experiment log unanalyzable.
      continue
    if "structural_batch" in payload:
      records.append(payload)
    if "status" in payload:
      terminal = payload
  summary = summarize(records, args.window, args.batch_cap)
  result = {
    "format": "cryptoqubo.structural-clause-trajectory.v1",
    "source": args.log.as_posix(),
    **summary,
    "terminal_status": None if terminal is None else terminal.get("status"),
    "interpretation": interpret_trajectory(summary, records),
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
