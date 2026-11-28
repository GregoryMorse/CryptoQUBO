#!/usr/bin/env python3
"""Compare matched CEGAR continuations using different flip half sizes."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from compare_balanced_flip_ab import _summary


def _read(path: Path) -> dict:
  return json.loads(path.read_text(encoding="utf-8"))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("arm_a", type=Path)
  parser.add_argument("arm_b", type=Path)
  parser.add_argument("trajectory_a", type=Path)
  parser.add_argument("trajectory_b", type=Path)
  parser.add_argument("--start-iteration", type=int, required=True)
  parser.add_argument("--start-clauses", type=int, required=True)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.start_iteration < 0 or args.start_clauses < 0:
    raise ValueError("continuation baselines must be nonnegative")

  payloads = [_read(args.arm_a), _read(args.arm_b)]
  trajectories = [_read(args.trajectory_a), _read(args.trajectory_b)]
  identity = (
    "modulus", "target", "left_basis", "right_basis",
    "active_semantic_count", "structural_clause_batch",
  )
  if any(payloads[0].get(key) != payloads[1].get(key)
         for key in identity):
    raise ValueError("A/B inputs do not describe the same structural search")
  if any(payload.get("balanced_coordinate_flip_enabled") is not True
         for payload in payloads):
    raise ValueError("both arms must enable balanced coordinate flips")

  def arm(payload: dict, trajectory: dict) -> dict:
    summary = _summary(payload)
    iterations = summary["iterations"] - args.start_iteration
    clauses = summary["structural_clauses"] - args.start_clauses
    if iterations < 0 or clauses < 0:
      raise ValueError("an A/B checkpoint precedes the continuation baseline")
    loop_seconds = float(summary["loop_seconds"])
    return {
      "balanced_flip_half_sizes": payload.get("balanced_flip_half_sizes"),
      "balanced_flip_largest_cadence": payload.get(
        "balanced_flip_largest_cadence", 1
      ),
      **summary,
      "continuation": {
        "iterations": iterations,
        "structural_clauses": clauses,
        "iterations_per_loop_second": iterations / loop_seconds,
        "clauses_per_loop_second": clauses / loop_seconds,
        "clauses_per_iteration": clauses / iterations if iterations else None,
      },
      "timing": {
        "event_count": trajectory.get("event_count"),
        "mean_master_seconds": trajectory["overall"].get(
          "mean_master_seconds"
        ),
        "maximum_master_seconds": trajectory["overall"].get(
          "maximum_master_seconds"
        ),
        "mean_structural_scan_seconds": trajectory["overall"].get(
          "mean_structural_scan_seconds"
        ),
        "maximum_structural_scan_seconds": trajectory["overall"].get(
          "maximum_structural_scan_seconds"
        ),
      },
    }

  arms = [arm(*item) for item in zip(payloads, trajectories)]

  def ratio(path: tuple[str, ...]) -> float | None:
    values = []
    for item in arms:
      value = item
      for key in path:
        value = value[key]
      values.append(value)
    return values[0] / values[1] if values[1] else None

  result = {
    "format": "cryptoqubo.balanced-half-size-ab.v1",
    "analysis": "matched balanced-flip half-size CEGAR comparison",
    "modulus": payloads[0]["modulus"],
    "target": payloads[0].get("target", 1),
    "left_basis": payloads[0]["left_basis"],
    "right_basis": payloads[0]["right_basis"],
    "active_semantic_count": payloads[0].get("active_semantic_count"),
    "structural_clause_batch": payloads[0].get("structural_clause_batch"),
    "continuation_baseline": {
      "iterations": args.start_iteration,
      "structural_clauses": args.start_clauses,
    },
    "arm_a": arms[0],
    "arm_b": arms[1],
    "continuation_iteration_rate_ratio_a_over_b": ratio(
      ("continuation", "iterations_per_loop_second")
    ),
    "continuation_clause_rate_ratio_a_over_b": ratio(
      ("continuation", "clauses_per_loop_second")
    ),
    "mean_scan_time_ratio_a_over_b": ratio(
      ("timing", "mean_structural_scan_seconds")
    ),
    "mean_master_time_ratio_a_over_b": ratio(
      ("timing", "mean_master_seconds")
    ),
    "interpretation_warning": (
      "This bounded matched continuation compares operational throughput. "
      "Neither timeout proves infeasibility, convergence, or asymptotic "
      "behavior, and a recognizer omitted from the faster arm may still "
      "supply a uniquely decisive clause on another trajectory."
    ),
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
