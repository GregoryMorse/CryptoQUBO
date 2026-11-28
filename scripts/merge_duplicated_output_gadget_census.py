#!/usr/bin/env python3
"""Merge exhaustive duplicated-output gadget census shards."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.enumerate_duplicated_output_q2_gadgets import (
  essential_input_indices,
  summarize,
)


def merge(paths: list[Path]) -> dict:
  payloads = [json.loads(path.read_text(encoding="utf-8")) for path in paths]
  if not payloads:
    raise ValueError("no shards")
  first = payloads[0]
  for payload in payloads:
    payload.setdefault("output_copies", 2)
  keys = (
    "input_count", "physical_variables", "output_copies",
    "coefficient_bound", "total_functions",
  )
  if any(any(payload[key] != first[key] for key in keys) for payload in payloads):
    raise ValueError("incompatible census shards")
  records = {}
  for payload in payloads:
    for record in payload["records"]:
      if "essential_inputs" not in record:
        essential = essential_input_indices(
          record["function_code"], first["input_count"],
        )
        record["essential_inputs"] = list(essential)
        record["essential_arity"] = len(essential)
      code = record["function_code"]
      if code in records and records[code] != record:
        raise ValueError(f"conflicting duplicate function {code}")
      records[code] = record
  expected = set(range(first["total_functions"]))
  if set(records) != expected:
    missing = sorted(expected - set(records))
    raise ValueError(f"incomplete census: {len(missing)} missing")
  return {
    "format": "cryptoqubo.duplicated-output-gadget-census.v1",
    "input_count": first["input_count"],
    "physical_variables": first["physical_variables"],
    "output_copies": first["output_copies"],
    "coefficient_bound": first["coefficient_bound"],
    "start_code": 0,
    "stop_code": first["total_functions"],
    "total_functions": first["total_functions"],
    "records": [records[code] for code in sorted(records)],
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("shards", type=Path, nargs="+")
  parser.add_argument("--output", type=Path, required=True)
  parser.add_argument("--positive-records-only", action="store_true")
  args = parser.parse_args()
  payload = merge(args.shards)
  all_records = payload["records"]
  counts = {
    status: sum(record["status"] == status for record in all_records)
    for status in ("sat", "unsat", "unknown")
  }
  text = summarize(
    all_records, payload["input_count"], payload["coefficient_bound"],
    payload["output_copies"],
  )
  if args.positive_records_only:
    payload["census_counts"] = counts
    payload["status_vector_sha256"] = hashlib.sha256("".join(
      {"sat": "S", "unsat": "U", "unknown": "?"}[record["status"]]
      for record in all_records
    ).encode("ascii")).hexdigest()
    payload["records_scope"] = (
      "SAT certificates only; exact aggregate status vector is archived in "
      "the research-result shards and committed by status_vector_sha256"
    )
    payload["records"] = [
      record for record in all_records if record["status"] == "sat"
    ]
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  text_path = args.output.with_suffix(".txt")
  temporary = text_path.with_suffix(text_path.suffix + ".tmp")
  temporary.write_text(text, encoding="utf-8")
  temporary.replace(text_path)
  print(json.dumps({
    "functions": len(all_records),
    **counts,
  }))


if __name__ == "__main__":
  main()
