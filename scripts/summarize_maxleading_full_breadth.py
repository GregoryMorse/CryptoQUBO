#!/usr/bin/env python3
"""Summarize a full-scope max-leading radix CEGAR breadth campaign."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("directory", type=Path)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  records = []
  identity = None
  for path in sorted(args.directory.glob("candidate*.json")):
    payload = json.loads(path.read_text(encoding="utf-8"))
    current_identity = (
      payload.get("modulus"), payload.get("target"),
      payload.get("active_semantic_count"),
    )
    if identity is None:
      identity = current_identity
    elif current_identity != identity:
      raise ValueError("candidate checkpoints do not have a common scope")
    loop_seconds = payload.get("loop_seconds")
    iterations = int(payload.get("iterations", 0))
    clauses = int(payload.get("structural_clauses", 0))
    records.append({
      "candidate": path.stem,
      "basis": payload.get("left_basis"),
      "status": payload.get("status"),
      "iterations": iterations,
      "structural_clauses": clauses,
      "clause_kind_counts": payload.get("clause_kind_counts", {}),
      "loop_seconds": loop_seconds,
      "iterations_per_loop_second": (
        iterations / float(loop_seconds) if loop_seconds else None
      ),
      "clauses_per_loop_second": (
        clauses / float(loop_seconds) if loop_seconds else None
      ),
      "coefficient_count": len(payload.get("coefficients", ())),
    })
  if not records or identity is None:
    raise ValueError("directory contains no candidate checkpoints")

  def names(key):
    return [item["candidate"] for item in sorted(
      records, key=lambda item: (-item[key], item["candidate"])
    )]

  result = {
    "format": "cryptoqubo.maxleading-full-breadth-summary.v1",
    "source_directory": args.directory.as_posix(),
    "modulus": identity[0],
    "target": identity[1],
    "active_semantic_count": identity[2],
    "candidate_count": len(records),
    "status_counts": {
      status: sum(item["status"] == status for item in records)
      for status in sorted({item["status"] for item in records})
    },
    "ranking_by_iterations": names("iterations"),
    "ranking_by_structural_clauses": names("structural_clauses"),
    "records": records,
    "interpretation_warning": (
      "A timeout ranking selects continuation trajectories; it is not a "
      "radix feasibility ordering or an asymptotic result."
    ),
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
