#!/usr/bin/env python3
"""Consolidate verified composite max-Q=2 SAT rows into durable research data."""

from __future__ import annotations

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SOURCES = (
  ROOT / "research_results" / "maxq2_tournament"
  / "composite_maxq2_census_upto23_20260813",
  ROOT / "research_results" / "maxq2_tournament"
  / "composite_wrapped_maxq2_15_16_20260813",
  ROOT / "research_results" / "maxq2_tournament"
  / "composite_unit_minimum_maxq2_20260813",
  ROOT / "research_results" / "maxq2_tournament"
  / "n18_unit_width4_maxq2_20260813",
)
OUTPUT = (
  ROOT / "research_results" / "fixed_modular_qubo"
  / "composite_maxq2_upto23_20260813" / "verified_sat.jsonl"
)


def collect() -> list[dict]:
  records: dict[tuple, dict] = {}
  for source_root in SOURCES:
    if not source_root.exists():
      continue
    for path in sorted(source_root.rglob("*.jsonl")):
      for line_number, line in enumerate(
          path.read_text(encoding="utf-8").splitlines(), start=1
      ):
        try:
          record = json.loads(line)
        except (TypeError, json.JSONDecodeError):
          continue
        if record.get("status") != "sat":
          continue
        if int(record.get("auxiliary_bits", 0)) != 0:
          continue
        if max(map(abs, record.get("coefficients", ())), default=0) > 2:
          continue
        record["source_campaign"] = (
          f"{path.relative_to(ROOT).as_posix()}:{line_number}"
        )
        identity = (
          int(record["modulus"]), tuple(record["left_basis"]),
          tuple(record["right_basis"]), tuple(record["coefficients"]),
        )
        records[identity] = record
  return [records[key] for key in sorted(records)]


def main() -> None:
  records = collect()
  OUTPUT.parent.mkdir(parents=True, exist_ok=True)
  temporary = OUTPUT.with_suffix(".jsonl.tmp")
  temporary.write_text(
    "".join(json.dumps(record, sort_keys=True) + "\n" for record in records),
    encoding="utf-8",
  )
  temporary.replace(OUTPUT)
  print(json.dumps({"output": str(OUTPUT), "records": len(records)}, indent=2))


if __name__ == "__main__":
  main()
