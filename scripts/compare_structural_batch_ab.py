#!/usr/bin/env python3
"""Compare matched structural-clause batch-size CEGAR runs."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from compare_balanced_flip_ab import _summary


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("batched", type=Path)
  parser.add_argument("control", type=Path)
  parser.add_argument("--batched-size", type=int, required=True)
  parser.add_argument("--control-size", type=int, default=1)
  parser.add_argument("--start-iteration", type=int, default=0)
  parser.add_argument("--start-clauses", type=int, default=0)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  batched = json.loads(args.batched.read_text(encoding="utf-8"))
  control = json.loads(args.control.read_text(encoding="utf-8"))
  identity = (
    "modulus", "target", "left_basis", "right_basis", "active_semantic_count",
    "balanced_coordinate_flip_enabled", "balanced_flip_half_sizes",
  )
  if any(batched.get(key) != control.get(key) for key in identity):
    raise ValueError("A/B inputs do not describe the same structural search")
  if batched.get("balanced_coordinate_flip_enabled") is not True:
    raise ValueError("balanced coordinate flips were not enabled")
  batched_summary = _summary(batched)
  control_summary = _summary(control)
  if args.start_iteration < 0 or args.start_clauses < 0:
    raise ValueError("continuation baselines must be nonnegative")
  for name, summary in (("batched", batched_summary),
                        ("control", control_summary)):
    if summary["iterations"] < args.start_iteration:
      raise ValueError(f"{name} iteration total precedes the baseline")
    if summary["structural_clauses"] < args.start_clauses:
      raise ValueError(f"{name} clause total precedes the baseline")

  def continuation(summary):
    iterations = summary["iterations"] - args.start_iteration
    clauses = summary["structural_clauses"] - args.start_clauses
    loop_seconds = summary["loop_seconds"]
    return {
      "iterations": iterations,
      "structural_clauses": clauses,
      "loop_seconds": loop_seconds,
      "iterations_per_loop_second": (
        iterations / float(loop_seconds) if loop_seconds else None
      ),
      "clauses_per_loop_second": (
        clauses / float(loop_seconds) if loop_seconds else None
      ),
      "clauses_per_iteration": clauses / iterations if iterations else None,
    }

  batched_continuation = continuation(batched_summary)
  control_continuation = continuation(control_summary)

  def ratio(key):
    denominator = control_continuation[key]
    return (batched_continuation[key] / denominator
            if denominator else None)

  result = {
    "format": "cryptoqubo.structural-batch-ab.v1",
    "analysis": "matched structural-clause batch-size CEGAR comparison",
    "modulus": batched["modulus"],
    "target": batched["target"],
    "left_basis": batched["left_basis"],
    "right_basis": batched["right_basis"],
    "active_semantic_count": batched.get("active_semantic_count"),
    "balanced_flip_half_sizes": batched.get("balanced_flip_half_sizes"),
    "batched_size": args.batched_size,
    "control_size": args.control_size,
    "batched": batched_summary,
    "control": control_summary,
    "continuation_baseline": {
      "iterations": args.start_iteration,
      "structural_clauses": args.start_clauses,
    },
    "batched_continuation": batched_continuation,
    "control_continuation": control_continuation,
    "continuation_iteration_ratio": ratio("iterations"),
    "continuation_structural_clause_ratio": ratio("structural_clauses"),
    "continuation_iteration_rate_ratio": ratio(
      "iterations_per_loop_second"
    ),
    "continuation_clause_rate_ratio": ratio("clauses_per_loop_second"),
    "interpretation_warning": (
      "One bounded trajectory demonstrates batching throughput, not p=83 "
      "closure or asymptotic scaling."
    ),
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
