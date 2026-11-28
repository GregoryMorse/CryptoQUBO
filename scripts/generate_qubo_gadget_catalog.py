#!/usr/bin/env python3
"""Generate the exact small-QUBO gadget JSON and compact text catalogs."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.gadget_catalog import GADGET_CATALOG


DEFAULT_OUTPUT = ROOT / "sat_qubo/data/qubo_gadgets.json"
DEFAULT_MINIMALITY = ROOT / "sat_qubo/data/qubo_gadget_minimality.json"


def payload(minimality_path: Path = DEFAULT_MINIMALITY) -> dict:
  minima = {}
  if minimality_path.exists():
    audit = json.loads(minimality_path.read_text(encoding="utf-8"))
    minima = {record["id"]: record for record in audit.get("records", [])}
  entries = []
  for gadget in GADGET_CATALOG:
    record = gadget.record()
    if gadget.identifier in minima:
      minimum = minima[gadget.identifier]
      record["fixed_relation_min_maxQ"] = minimum[
        "minimum_fixed_relation_maxQ"
      ]
      record["fixed_relation_min_maxQ_proven"] = minimum[
        "minimum_fixed_relation_maxQ_proven"
      ]
      record["minimality_scope"] = minimum["scope"]
    entries.append(record)
  return {
    "format": "cryptoqubo.exact-qubo-gadget-catalog.v1",
    "coefficient_convention": (
      "H=constant+sum(linear[v]*v)+sum(q[u,v]*u*v); all variables Boolean"
    ),
    "selection_priority": (
      "semantic correctness, physical-variable count, max|Q|, couplers, nnz"
    ),
    "entries": entries,
  }


def summary(data: dict) -> str:
  lines = [
    "# Exact reusable QUBO gadgets (generated; do not edit)",
    "# id physical/interface+witness maxQ fields/couplers nnz gap relation",
  ]
  for row in data["entries"]:
    lines.append(
      f"id={row['id']} vars={row['physical_variables']}="
      f"{row['interface_variables']}+{row['witness_variables']} "
      f"max|Q|={row['max_abs_coefficient']} "
      f"max|h|={row['max_abs_field']} "
      f"max|J|={row['max_abs_coupler']} "
      f"couplers={row['quadratic_couplers']} "
      f"nnz={row['nonzero_coefficients']} gap={row['positive_gap']} "
      + (
        f"fixed-relation-minQ={row['fixed_relation_min_maxQ']} "
        if row.get("fixed_relation_min_maxQ_proven") else ""
      )
      + f"zeros={row['zero_rows']} relation={row['relation']}"
    )
    lines.append(f"  H={row['formula']}")
  return "\n".join(lines) + "\n"


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
  parser.add_argument("--minimality", type=Path, default=DEFAULT_MINIMALITY)
  args = parser.parse_args()
  data = payload(args.minimality)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  text_path = args.output.with_suffix(".txt")
  temporary = text_path.with_suffix(text_path.suffix + ".tmp")
  temporary.write_text(summary(data), encoding="utf-8")
  temporary.replace(text_path)
  print(f"wrote {len(data['entries'])} exact gadgets to {args.output}")


if __name__ == "__main__":
  main()
