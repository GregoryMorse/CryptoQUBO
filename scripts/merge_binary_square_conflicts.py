#!/usr/bin/env python3
"""Merge exact one-bit-refinement conflicts from compatible checkpoints."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def _width(payload: dict[str, object]) -> int:
  value = payload.get("target_width", payload.get("width"))
  if not isinstance(value, int):
    raise ValueError("checkpoint has no integer target width")
  return value


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("inputs", nargs="+", type=Path)
  parser.add_argument("--output", required=True, type=Path)
  args = parser.parse_args()

  payloads = [
    json.loads(path.read_text(encoding="utf-8")) for path in args.inputs
  ]
  widths = {_width(payload) for payload in payloads}
  relations = {payload.get("relation") for payload in payloads}
  codebooks = {
    payload.get("source_codebook", "known") for payload in payloads
  }
  if len(widths) != 1 or relations != {"unsigned-binary-square"}:
    raise ValueError("all checkpoints must describe the same square width")
  if len(codebooks) != 1:
    raise ValueError("conflicts from different source codebooks cannot be merged")

  # A repeated SAT clause can carry different exact lower-row certificates.
  # Keeping their union installs every useful exposure constraint on resume.
  merged: dict[tuple[tuple[int, int], ...], set[int]] = {}
  input_conflicts = 0
  for payload in payloads:
    for conflict in payload.get("conflicts", ()):
      input_conflicts += 1
      choices = tuple(sorted(
        (int(original), int(bit))
        for original, bit in conflict["choices"]
      ))
      merged.setdefault(choices, set()).update(
        int(row) for row in conflict["lower_rows"]
      )

  result = {
    "relation": "unsigned-binary-square",
    "source_width": next(iter(widths)) - 1,
    "target_width": next(iter(widths)),
    "source_codebook": next(iter(codebooks)),
    "construction": "merged-exact-one-bit-refinement-conflicts",
    "source_files": [str(path) for path in args.inputs],
    "input_conflicts": input_conflicts,
    "unique_conflicts": len(merged),
    "conflicts": [
      {
        "choices": choices,
        "lower_rows": sorted(lower_rows),
      }
      for choices, lower_rows in sorted(merged.items())
    ],
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    "output": str(args.output),
    "input_conflicts": input_conflicts,
    "unique_conflicts": len(merged),
  }))


if __name__ == "__main__":
  main()
