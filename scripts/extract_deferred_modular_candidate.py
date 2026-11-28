#!/usr/bin/env python3
"""Extract one deferred complete codebook as a forced candidate-group file."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def row_id(row: list[int]) -> int:
  # CodebookCegar enumerates itertools.product lexicographically, so the first
  # Boolean coordinate is the most-significant bit of the truth-table row id.
  width = len(row)
  return sum(
    int(bit) << (width - 1 - index) for index, bit in enumerate(row)
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--candidate-groups", type=Path, required=True)
  parser.add_argument("--checkpoint", type=Path, required=True)
  parser.add_argument("--deferred-index", type=int, required=True)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  source = json.loads(args.candidate_groups.read_text(encoding="utf-8"))
  checkpoint = json.loads(args.checkpoint.read_text(encoding="utf-8"))
  identity = (
    source.get("modulus"), source.get("target"),
    source.get("left_basis"), source.get("right_basis"),
  )
  expected = (
    checkpoint.get("modulus"), checkpoint.get("target"),
    checkpoint.get("left_basis"), checkpoint.get("right_basis"),
  )
  if identity != expected:
    raise ValueError("checkpoint and candidate groups describe different problems")

  deferred = checkpoint.get("deferred_candidate_clauses", ())
  if not 0 <= args.deferred_index < len(deferred):
    raise IndexError("deferred index is outside the checkpoint queue")
  selected = set(map(int, deferred[args.deferred_index]))
  consumed = set()
  forced_groups = []
  for group in source["candidate_groups"]:
    rows = group["rows"]
    chosen = [row for row in rows if row_id(row) in selected]
    if len(rows) == 1:
      if chosen:
        raise ValueError("fixed group unexpectedly appears in deferred clause")
      chosen = rows
    if len(chosen) != 1:
      raise ValueError(
        f"semantic group {group['semantic']} has {len(chosen)} deferred rows"
      )
    consumed.add(row_id(chosen[0]))
    forced_groups.append({"semantic": group["semantic"], "rows": chosen})
  if consumed & selected != selected:
    missing = sorted(selected - consumed)
    raise ValueError(f"deferred rows absent from candidate file: {missing}")

  payload = {
    "format": "cryptoqubo.deferred-forced-candidate.v1",
    "modulus": source["modulus"],
    "target": source["target"],
    "left_basis": source["left_basis"],
    "right_basis": source["right_basis"],
    "source_candidate_groups": str(args.candidate_groups),
    "source_checkpoint": str(args.checkpoint),
    "deferred_index": args.deferred_index,
    "minimum_candidates_per_fiber": 1,
    "mean_candidates_per_fiber": 1.0,
    "maximum_candidates_per_fiber": 1,
    "candidate_groups": forced_groups,
    "auxiliary_bits": 0,
    "candidate_zero_witnesses": [
      [group["semantic"], group["rows"][0], []]
      for group in forced_groups
    ],
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    "output": str(args.output),
    "deferred_index": args.deferred_index,
    "semantic_groups": len(forced_groups),
    "selected_variable_rows": len(selected),
  }))


if __name__ == "__main__":
  main()
