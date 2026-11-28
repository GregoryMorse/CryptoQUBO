#!/usr/bin/env python3
"""Merge and validate a sharded symmetric vector-cell census."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("input_directory", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  paths = sorted(args.input_directory.glob("shard*.json"))
  shards = [json.loads(path.read_text(encoding="utf-8")) for path in paths]
  if not shards:
    raise RuntimeError("no symmetric vector-cell shards found")
  signature = {
    (shard["format"], shard["input_count"], shard["output_count"],
     shard["total_functions"], shard["total_output_alias_classes"],
     shard["shard_count"])
    for shard in shards
  }
  if len(signature) != 1:
    raise RuntimeError("inconsistent symmetric vector-cell shards")
  shard_count = shards[0]["shard_count"]
  if {shard["shard_index"] for shard in shards} != set(range(shard_count)):
    raise RuntimeError("incomplete symmetric vector-cell shard set")
  records = [record for shard in shards for record in shard["records"]]
  expected = shards[0]["total_output_alias_classes"]
  if len(records) != expected:
    raise RuntimeError(f"expected {expected} classes, got {len(records)}")
  codes = [record["canonical_code"] for record in records]
  if len(codes) != len(set(codes)):
    raise RuntimeError("duplicate canonical symmetric vector-cell class")
  members = [member for record in records for member in record["orbit_members"]]
  if len(members) != shards[0]["total_functions"] \
      or len(members) != len(set(members)):
    raise RuntimeError("output-alias orbits do not cover every function")
  records.sort(key=lambda record: record["canonical_code"])
  payload = {
    key: shards[0][key] for key in (
      "format", "input_count", "output_count", "coefficient_bound",
      "total_functions", "total_output_alias_classes",
    )
  }
  payload.update({
    "shard_index": 0,
    "shard_count": 1,
    "sat_classes": sum(record["status"] == "sat" for record in records),
    "unsat_classes": sum(record["status"] == "unsat" for record in records),
    "unknown_classes": sum(record["status"] == "unknown" for record in records),
    "records": records,
  })
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "input_count", "output_count", "total_output_alias_classes",
    "sat_classes", "unsat_classes", "unknown_classes",
  )}))


if __name__ == "__main__":
  main()
