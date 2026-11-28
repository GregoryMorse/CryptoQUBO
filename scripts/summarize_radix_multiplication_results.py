#!/usr/bin/env python3
"""Summarize exact and partial redundant-radix multiplication checkpoints."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("directory", type=Path)
  parser.add_argument("--top", type=int, default=30)
  args = parser.parse_args()

  records = []
  statuses = {}
  for path in args.directory.rglob("*.json"):
    try:
      payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
      continue
    if payload.get("relation") != "radix-multiplication":
      continue
    status = str(payload.get("status", "unknown"))
    statuses[status] = statuses.get(status, 0) + 1
    closure = int(payload.get("closure_size") or 0)
    active = len(payload.get("active_pairs", ()))
    coefficients = tuple(payload.get("coefficients", ()))
    records.append({
      "path": path.as_posix(),
      "status": status,
      "active": active,
      "closure": closure,
      "visible": payload.get("visible_variables"),
      "auxiliary": payload.get("auxiliary_bits"),
      "maximum_coefficient": (
        max(map(abs, coefficients)) if coefficients else None
      ),
      "nonzero_coefficients": sum(value != 0 for value in coefficients),
      "iterations": payload.get("iterations"),
      "first_basis": payload.get("first_basis"),
      "second_basis": payload.get("second_basis"),
      "output_basis": payload.get("output_basis"),
    })
  records.sort(key=lambda row: (
    -int(row["status"] == "sat"),
    -row["closure"],
    row["visible"] if row["visible"] is not None else 10**9,
    row["maximum_coefficient"] if row["maximum_coefficient"] is not None else 10**30,
    row["path"],
  ))
  print(json.dumps({
    "directory": args.directory.as_posix(),
    "checkpoints": len(records),
    "statuses": statuses,
    "full_sat": [row for row in records if row["status"] == "sat"],
    "top": records[:args.top],
  }, indent=2))


if __name__ == "__main__":
  main()
