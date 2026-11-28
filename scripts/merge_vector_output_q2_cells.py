#!/usr/bin/env python3
"""Merge and validate the complete 3-input/2-output max-Q2 cell census."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("input_directory", type=Path)
  parser.add_argument(
    "--output", type=Path,
    default=Path("sat_qubo/data/qubo_zero_aux_vector_cells_q2.json"),
  )
  args = parser.parse_args()
  shards = [
    json.loads(path.read_text(encoding="utf-8"))
    for path in sorted(args.input_directory.glob("shard_*.json"))
  ]
  if not shards:
    raise RuntimeError("no census shards found")
  formats = {shard["format"] for shard in shards}
  bounds = {shard["coefficient_bound"] for shard in shards}
  if len(formats) != 1 or len(bounds) != 1:
    raise RuntimeError("inconsistent shard formats or coefficient bounds")
  coefficient_bound = int(next(iter(bounds)))
  shard_count = shards[0]["shard_count"]
  indices = {shard["shard_index"] for shard in shards}
  if indices != set(range(shard_count)):
    raise RuntimeError(f"incomplete shard set: {sorted(indices)} / {shard_count}")
  records = [record for shard in shards for record in shard["records"]]
  expected_classes = shards[0]["total_permutation_classes"]
  if len(records) != expected_classes:
    raise RuntimeError(f"expected {expected_classes} classes, got {len(records)}")
  codes = [record["canonical_code"] for record in records]
  if len(codes) != len(set(codes)):
    raise RuntimeError("duplicate canonical relation classes")
  members = [member for record in records for member in record["orbit_members"]]
  if len(members) != 65536 or len(set(members)) != 65536:
    raise RuntimeError("safe permutation orbits do not cover all 65,536 relations")
  records.sort(key=lambda record: record["canonical_code"])
  payload = {
    "format": next(iter(formats)),
    "scope": (
      "complete deterministic maps {0,1}^3 -> {0,1}^2; one exact ILP "
      "per safe input/output-coordinate permutation orbit"
    ),
    "input_count": 3,
    "output_count": 2,
    "physical_variables": 5,
    "coefficient_bound": coefficient_bound,
    "total_functions": 65536,
    "total_permutation_classes": expected_classes,
    "sat_classes": sum(record["status"] == "sat" for record in records),
    "unsat_classes": sum(record["status"] == "unsat" for record in records),
    "unknown_classes": sum(record["status"] == "unknown" for record in records),
    "records": records,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  lines = [
    "# Complete zero-hidden-auxiliary 3-input/2-output "
    f"max-Q{coefficient_bound} cells",
    f"# functions=65536 safe-permutation-classes={expected_classes} "
    f"sat={payload['sat_classes']} unsat={payload['unsat_classes']} "
    f"unknown={payload['unknown_classes']}",
    "# code outputs(000..111) orbit nnz L1 coefficients",
  ]
  for record in records:
    if record["status"] != "sat":
      continue
    lines.append(
      f"code={record['canonical_code']} "
      f"outputs={','.join(map(str, record['output_words_lsb_first']))} "
      f"orbit={record['orbit_size']} nnz={record['nnz']} L1={record['L1']} "
      f"Q={tuple(record['coefficient_vector'])}"
    )
  text_path = args.output.with_suffix(".txt")
  temporary = text_path.with_suffix(text_path.suffix + ".tmp")
  temporary.write_text("\n".join(lines) + "\n", encoding="utf-8")
  temporary.replace(text_path)
  print(json.dumps({key: payload[key] for key in (
    "total_functions", "total_permutation_classes", "sat_classes",
    "unsat_classes", "unknown_classes",
  )}))


if __name__ == "__main__":
  main()
