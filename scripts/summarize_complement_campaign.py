#!/usr/bin/env python3
"""Summarize alternating complement-search campaign checkpoints."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("directories", nargs="+", type=Path)
  parser.add_argument("--top", type=int, default=10)
  args = parser.parse_args()

  records = []
  statuses: Counter[str] = Counter()
  for directory in args.directories:
    for path in directory.glob("*.json"):
      if path.name == "manifest.json":
        continue
      try:
        payload = json.loads(path.read_text(encoding="utf-8"))
      except (OSError, ValueError):
        continue
      status = str(payload.get("status", "missing"))
      statuses[status] += 1
      diagnostic = payload.get("diagnostic") or {}
      score = diagnostic.get("score") or (float("inf"), 0.0, 0.0)
      records.append({
        "path": str(path),
        "status": status,
        "modulus": payload.get("modulus"),
        "target": payload.get("target"),
        "basis": payload.get("left_basis"),
        "backend": diagnostic.get("backend"),
        "restart": diagnostic.get("restart"),
        "step": diagnostic.get("step"),
        "soft_zero": diagnostic.get("soft_zero_bound"),
        "margin": diagnostic.get("normalized_margin"),
        "active_rows": diagnostic.get("active_global_rows"),
        "score": score,
      })

  def rank(record: dict[str, object]) -> tuple[float, float, float]:
    soft = record["soft_zero"]
    margin = record["margin"]
    score = record["score"]
    return (
      float(soft) if soft is not None else float(score[0]),
      -(float(margin) if margin is not None else -float(score[1])),
      float(score[2]),
    )

  output = {
    "files": len(records),
    "statuses": dict(statuses),
    "top": sorted(records, key=rank)[:args.top],
  }
  print(json.dumps(output, indent=2))


if __name__ == "__main__":
  main()
