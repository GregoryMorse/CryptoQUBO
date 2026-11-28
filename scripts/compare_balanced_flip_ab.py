#!/usr/bin/env python3
"""Compare matched complement-CEGAR runs with and without one recognizer."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def _summary(payload):
  iterations = int(payload.get("iterations", 0))
  structural_clauses = int(payload.get(
    "structural_clauses", payload.get("trade_clauses", 0)
  ))
  clauses = len(payload.get("clauses", ()))
  loop_seconds = payload.get("loop_seconds")
  return {
    "status": payload.get("status"),
    "iterations": iterations,
    "clauses": clauses,
    "certificates": len(payload.get("certificates", ())),
    "heuristic_clauses": int(payload.get("heuristic_clauses", 0)),
    "structural_clauses": structural_clauses,
    "clause_kind_counts": payload.get(
      "clause_kind_counts", payload.get("trade_kind_counts", {})
    ),
    "residual_theory_clauses": clauses - structural_clauses,
    "elapsed_seconds": payload.get("elapsed_seconds"),
    "loop_seconds": loop_seconds,
    "iterations_per_loop_second": (
      iterations / float(loop_seconds) if loop_seconds else None
    ),
  }


def compare(library_path: Path, baseline_path: Path):
  library = json.loads(library_path.read_text(encoding="utf-8"))
  baseline = json.loads(baseline_path.read_text(encoding="utf-8"))
  keys = ("modulus", "target", "left_basis", "right_basis")
  if any(library.get(key) != baseline.get(key) for key in keys):
    raise ValueError("A/B inputs do not describe the same modular leaf")
  if library.get("balanced_coordinate_flip_enabled") is not True:
    raise ValueError("library arm did not enable balanced coordinate flips")
  if baseline.get("balanced_coordinate_flip_enabled") is not False:
    raise ValueError("baseline arm did not disable balanced coordinate flips")
  library_summary = _summary(library)
  baseline_summary = _summary(baseline)
  return {
    "analysis": "matched balanced-coordinate-flip CEGAR A/B comparison",
    "modulus": library["modulus"],
    "target": library.get("target", 1),
    "left_basis": library["left_basis"],
    "right_basis": library["right_basis"],
    "library": library_summary,
    "baseline": baseline_summary,
    "iteration_difference": (
      library_summary["iterations"] - baseline_summary["iterations"]
    ),
    "iteration_ratio": (
      library_summary["iterations"] / baseline_summary["iterations"]
      if baseline_summary["iterations"] else None
    ),
    "residual_theory_clause_difference": (
      library_summary["residual_theory_clauses"]
      - baseline_summary["residual_theory_clauses"]
    ),
    "interpretation_warning": (
      "One bounded run measures pruning/throughput on one trajectory; it does "
      "not establish asymptotic scaling or a bounded number of new families."
    ),
  }


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("library", type=Path)
  parser.add_argument("baseline", type=Path)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  result = compare(args.library, args.baseline)
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
