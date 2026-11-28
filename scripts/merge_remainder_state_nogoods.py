#!/usr/bin/env python3
"""Merge compatible lifted-codebook Farkas nogoods."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def canonical_item(item):
  return (
    tuple(map(int, item["original"])),
    tuple(map(int, item["auxiliary"])),
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("sources", type=Path, nargs="+")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  payloads = [
    json.loads(path.read_text(encoding="utf-8")) for path in args.sources
  ]
  compatibility_keys = (
    "modulus", "target", "left_basis", "right_basis",
    "original_variables", "quotient_variables",
    "remainder_state_variables", "total_variables",
  )
  reference = {
    key: payloads[0].get(key) for key in compatibility_keys
  }
  for path, payload in zip(args.sources[1:], payloads[1:]):
    actual = {key: payload.get(key) for key in compatibility_keys}
    if actual != reference:
      raise ValueError(f"incompatible nogood source: {path}")

  unique = set()
  raw_count = 0
  for payload in payloads:
    for raw_clause in payload.get("nogoods_lifted", ()):
      raw_count += 1
      unique.add(tuple(sorted(canonical_item(item) for item in raw_clause)))
  clauses = sorted(unique, key=lambda clause: (len(clause), clause))
  result = {
    "format": "cryptoqubo.remainder-state-merged-nogoods.v1",
    **reference,
    "source_files": [str(path) for path in args.sources],
    "raw_nogoods": raw_count,
    "unique_nogoods": len(clauses),
    "duplicate_nogoods": raw_count - len(clauses),
    "nogoods_lifted": [[
      {"original": list(original), "auxiliary": list(auxiliary)}
      for original, auxiliary in clause
    ] for clause in clauses],
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    key: value for key, value in result.items() if key != "nogoods_lifted"
  }, indent=2))


if __name__ == "__main__":
  main()
