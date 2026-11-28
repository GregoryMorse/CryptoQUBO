#!/usr/bin/env python3
"""Summarize verified dyadic symmetric-vector window campaigns."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def summarize(paths: list[Path]) -> dict:
  records = []
  for path in paths:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if payload.get("format") != "cryptoqubo.dyadic-symmetric-vector-window.v1":
      raise ValueError(f"unexpected result format in {path}")
    if payload["status"] == "sat" and not payload.get("verified"):
      raise AssertionError(f"unverified SAT result in {path}")
    records.append((path, payload))
  hits = [
    {
      "path": str(path),
      "radix_variables": payload["result"]["radix_variables"],
      "novel_state_count": payload["result"]["novel_state_count"],
      "input_count": payload["input_count"],
      "output_count": payload["output_count"],
      "removal_index": payload["removal_index"],
    }
    for path, payload in records if payload["status"] == "sat"
  ]
  hits.sort(key=lambda hit: (
    hit["radix_variables"], hit["novel_state_count"], hit["path"],
  ))
  lift_histogram = {}
  for _path, payload in records:
    lift = str(payload.get("best_2adic_lift_bits", 0))
    lift_histogram[lift] = lift_histogram.get(lift, 0) + 1
  return {
    "format": "cryptoqubo.dyadic-symmetric-vector-window-summary.v1",
    "records": len(records),
    "status_histogram": {
      status: sum(payload["status"] == status for _path, payload in records)
      for status in ("sat", "exhausted", "timeout")
    },
    "best_2adic_lift_histogram": dict(sorted(
      lift_histogram.items(), key=lambda item: int(item[0])
    )),
    "verified_hits": hits,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("inputs", nargs="+", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  paths = []
  for value in args.inputs:
    if value.is_dir():
      paths.extend(sorted(value.glob("*.json")))
    else:
      paths.append(value)
  payload = summarize(paths)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
