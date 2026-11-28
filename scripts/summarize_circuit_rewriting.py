#!/usr/bin/env python3
"""Generate a compact Markdown index of circuit-rewriting experiments."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument(
    "--directory",
    type=Path,
    default=Path("research_results/circuit_rewriting"),
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  output = args.output or args.directory / "summary.md"
  rows = []
  for path in args.directory.glob("*.json"):
    try:
      payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
      continue
    if payload.get("format") != "cryptoqubo.modular-monomial-dag-rewrite":
      continue
    circuit_cost = payload.get("circuit_cost") or {}
    search = payload.get("search") or {}
    total_auxiliary = payload.get(
      "total_auxiliary_upper_bound_with_reserved"
    )
    required_scale = payload.get("required_crt_scale")
    target_bits = search.get("crt_target_bits")
    if (
      required_scale is None
      and total_auxiliary is not None
      and target_bits is not None
    ):
      required_scale = total_auxiliary / (
        math.log2(target_bits) * math.log2(payload["modulus"])
      )
    rows.append({
      "modulus": payload["modulus"],
      "relation": payload["relation"],
      "kind": payload["map_kind"],
      "status": payload["status"],
      "budget": search.get("total_auxiliary_budget"),
      "raw": payload.get("seed_auxiliaries"),
      "circuit": circuit_cost.get("total_auxiliaries"),
      "reserved": payload.get("reserved_auxiliaries", 0),
      "total": total_auxiliary,
      "coefficient": payload.get("maximum_absolute_coefficient"),
      "terms": payload.get("nonzero_quadratic_terms"),
      "required_scale": required_scale,
      "source": payload.get("best_source"),
      "file": path.name,
    })
  rows.sort(key=lambda row: (
    row["modulus"], row["relation"], row["kind"], row["file"]
  ))

  lines = [
    "# Circuit-rewriting results",
    "",
    "Budgets are total local allowances derived from the selected global "
    "CRT target. `reserved` includes domain penalties and any explicitly "
    "reserved adapter width. Generated circuit QUBOs are exhaustively "
    "truth-table validated on every cared row. Exposed XOR quotient bits "
    "are counted once when reused as circuit signals.",
    "",
    "| modulus | relation | representation | status | budget | seed aux | "
    "circuit aux | reserved | total aux | max coefficient | quadratic "
    "terms | required scale | best source |",
    "|---:|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|:---|",
  ]
  for row in rows:
    def show(value):
      return "" if value is None else str(value)
    lines.append(
      f"| [{row['modulus']}]({row['file']}) | {row['relation']} | "
      f"{row['kind']} | {row['status']} | {show(row['budget'])} | "
      f"{show(row['raw'])} | {show(row['circuit'])} | "
      f"{show(row['reserved'])} | {show(row['total'])} | "
      f"{show(row['coefficient'])} | {show(row['terms'])} | "
      f"{show(None if row['required_scale'] is None else round(row['required_scale'], 3))} | "
      f"{show(row['source'])} |"
    )
  output.parent.mkdir(parents=True, exist_ok=True)
  temporary = output.with_suffix(output.suffix + ".tmp")
  temporary.write_text("\n".join(lines) + "\n", encoding="utf-8")
  temporary.replace(output)
  print(output)


if __name__ == "__main__":
  main()
