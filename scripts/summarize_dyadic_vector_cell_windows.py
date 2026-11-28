#!/usr/bin/env python3
"""Summarize verified multi-output dyadic window/cascade campaigns."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path


FORMATS = {
  "cryptoqubo.dyadic-vector-cell-window.v1": "single",
  "cryptoqubo.dyadic-vector-cell-cascade.v1": "cascade",
}


def effective_status(payload: dict) -> str | None:
  """Upgrade legacy `not_found` records when their declared grammar closed."""
  status = payload.get("status")
  if status != "not_found" or (
      payload.get("input_triples_completed") != payload.get("input_triples")
  ):
    return status
  if payload.get("format") == "cryptoqubo.dyadic-vector-cell-cascade.v1":
    return "exhausted"
  if payload.get("format") == "cryptoqubo.dyadic-vector-cell-window.v1" and (
      payload.get("map_offset", 0) == 0
      and payload.get("labeled_relation_maps")
      == payload.get("available_labeled_maps_at_bound")
  ):
    return "exhausted"
  return status


def summarize(root: Path) -> dict:
  groups = defaultdict(list)
  malformed = []
  for path in sorted(root.rglob("*.json")):
    try:
      payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
      malformed.append({"path": str(path), "error": str(error)})
      continue
    grammar = FORMATS.get(payload.get("format"))
    if grammar is None:
      continue
    if payload.get("status") == "sat" and not payload.get("verified"):
      raise AssertionError(f"unverified SAT record: {path}")
    key = (
      grammar,
      payload.get("backend"),
      payload.get("coefficient_bound"),
      payload.get("removal_count"),
    )
    groups[key].append((path, payload))
  records = []
  for key, rows in sorted(groups.items(), key=lambda item: str(item[0])):
    statuses = Counter(effective_status(payload) for _path, payload in rows)
    records.append({
      "grammar": key[0],
      "backend": key[1],
      "coefficient_bound": key[2],
      "removal_count": key[3],
      "files": len(rows),
      "statuses": dict(sorted(statuses.items())),
      "verified_sat": sum(
        payload.get("status") == "sat" and payload.get("verified")
        for _path, payload in rows
      ),
      "input_triples_completed": sum(
        int(payload.get("input_triples_completed") or 0)
        for _path, payload in rows
      ),
      "decoder_tests": sum(
        int(payload.get("exact_decoder_tests")
            or payload.get("distinct_decoder_tests") or 0)
        for _path, payload in rows
      ),
      "generated_compositions": sum(
        int(payload.get("generated_compositions") or 0)
        for _path, payload in rows
      ),
      "seconds": sum(
        float(payload.get("seconds") or 0.0) for _path, payload in rows
      ),
      "paths": [str(path) for path, _payload in rows],
    })
  return {
    "format": "cryptoqubo.dyadic-vector-cell-campaign-summary.v1",
    "root": str(root),
    "campaign_records": sum(record["files"] for record in records),
    "verified_sat": sum(record["verified_sat"] for record in records),
    "groups": records,
    "malformed": malformed,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("root", type=Path)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  result = summarize(args.root)
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(args.output.suffix + ".tmp")
    temporary.write_text(rendered, encoding="utf-8")
    temporary.replace(args.output)


if __name__ == "__main__":
  main()
