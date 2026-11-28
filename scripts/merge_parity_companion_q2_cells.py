#!/usr/bin/env python3
"""Validate and compact the complete parity-companion max-Q2 census."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("input_directory", type=Path)
  parser.add_argument(
    "--output", type=Path,
    default=Path("sat_qubo/data/qubo_zero_aux_parity_companions_q2.json"),
  )
  args = parser.parse_args()
  shards = [
    json.loads(path.read_text(encoding="utf-8"))
    for path in sorted(args.input_directory.glob("shard_*.json"))
  ]
  if not shards:
    raise RuntimeError("no parity-companion shards found")
  shard_count = shards[0]["shard_count"]
  if {shard["shard_index"] for shard in shards} != set(range(shard_count)):
    raise RuntimeError("incomplete parity-companion shard set")
  records = [record for shard in shards for record in shard["records"]]
  expected = shards[0]["total_jobs_with_parity_phase"]
  if len(records) != expected:
    raise RuntimeError(f"expected {expected} jobs, got {len(records)}")
  for phase in (False, True):
    members = {
      tuple(member)
      for record in records if record["parity_complement"] == phase
      for member in record["safe_orbit_members"]
    }
    if len(members) != 256 * 257 // 2:
      raise RuntimeError(f"incomplete companion-pair coverage for phase {phase}")
  sat = sorted(
    (record for record in records if record["status"] == "sat"),
    key=lambda record: (
      record["parity_complement"], record["companion_codes"]
    ),
  )
  payload = {
    "format": "cryptoqubo.parity-companion-q2-cell-census.v1",
    "scope": (
      "complete unordered pairs of 3-input Boolean companion functions, "
      "both parity phases, modulo safe input permutations"
    ),
    "physical_variables": 6,
    "coefficient_bound": 2,
    "unordered_companion_pairs_per_phase": 256 * 257 // 2,
    "safe_pair_classes_per_phase": shards[0]["safe_pair_classes"],
    "total_exact_jobs": expected,
    "sat_classes": len(sat),
    "unsat_classes": sum(record["status"] == "unsat" for record in records),
    "unknown_classes": sum(record["status"] == "unknown" for record in records),
    "sat_records": sat,
    "full_shards": str(args.input_directory),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  lines = [
    "# Complete max-Q2 exposed parity-companion census",
    f"# exact-jobs={expected} sat={len(sat)} "
    f"unsat={payload['unsat_classes']} unknown={payload['unknown_classes']}",
    "# parity-complement companion-codes orbit nnz L1 coefficients",
  ]
  for record in sat:
    lines.append(
      f"parity-complement={int(record['parity_complement'])} "
      f"companions={tuple(record['companion_codes'])} "
      f"orbit={record['safe_orbit_size']} nnz={record['nnz']} "
      f"L1={record['L1']} Q={tuple(record['coefficient_vector'])}"
    )
  text_path = args.output.with_suffix(".txt")
  temporary = text_path.with_suffix(text_path.suffix + ".tmp")
  temporary.write_text("\n".join(lines) + "\n", encoding="utf-8")
  temporary.replace(text_path)
  print(json.dumps({key: payload[key] for key in (
    "total_exact_jobs", "sat_classes", "unsat_classes", "unknown_classes"
  )}))


if __name__ == "__main__":
  main()
