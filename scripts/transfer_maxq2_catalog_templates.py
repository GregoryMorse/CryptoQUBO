#!/usr/bin/env python3
"""Relabel verified max-Q2 catalog coefficient geometries at a new modulus."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.generate_qubo_mod_maxq2_cache import collect_candidates
from scripts.search_maxq2_template_radix_labels import (
  atomic_json,
  energy_support,
  solve_template,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("target_modulus", type=int)
  parser.add_argument("--source-moduli", type=int, nargs="+", default=(64, 128, 256))
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--output-dir", type=Path, required=True)
  args = parser.parse_args()
  grouped = collect_candidates()
  records = []
  for source_modulus in args.source_moduli:
    for source_index, candidate in enumerate(grouped.get(source_modulus, ())):
      coefficients = tuple(map(int, candidate.get("coefficients") or ()))
      if not coefficients or max(map(abs, coefficients)) > 2:
        continue
      left_width = len(candidate["left_basis"])
      right_width = len(candidate["right_basis"])
      zeros, minimum, maximum = energy_support(
        coefficients, left_width, right_width
      )
      if len(zeros) < args.target_modulus - 1 or minimum < 0:
        continue
      metadata = {
        "source_modulus": source_modulus,
        "source_index": source_index,
        "source": str(candidate.get("source")),
        "source_left_basis": list(map(int, candidate["left_basis"])),
        "source_right_basis": list(map(int, candidate["right_basis"])),
        "source_zero_support": len(zeros),
        "source_energy_range": [minimum, maximum],
      }
      result = solve_template(
        args.target_modulus, left_width, right_width, coefficients,
        timeout=args.timeout, threads=args.threads,
        seed=20260815 + source_modulus, metadata=metadata,
      )
      path = args.output_dir / (
        f"p{args.target_modulus}_from_p{source_modulus}_"
        f"candidate_{source_index}.json"
      )
      atomic_json(path, result)
      row = {
        "path": str(path), "source_modulus": source_modulus,
        "left_width": left_width, "right_width": right_width,
        "zero_support": len(zeros), "status": result["status"],
        "solver_status": result["solver_status"],
        "verified": result["verified"],
        "left_basis": result["left_basis"],
        "right_basis": result["right_basis"],
        "elapsed_seconds": result["elapsed_seconds"],
      }
      records.append(row)
      print(json.dumps(row), flush=True)
      if result["status"] == "sat":
        break
    if records and records[-1]["status"] == "sat":
      break
  summary = {
    "format": "cryptoqubo.catalog-template-transfer.v1",
    "target_modulus": args.target_modulus,
    "records": records,
    "sat": any(row["status"] == "sat" for row in records),
  }
  atomic_json(args.output_dir / "summary.json", summary)
  print(json.dumps(summary, indent=2))


if __name__ == "__main__":
  main()
