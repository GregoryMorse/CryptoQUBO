#!/usr/bin/env python3
"""Generate exact carry-MDD versus QUBO-exposure frontier measurements."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.multiplication_information_width import (
  interior_carry_mdd_measurement,
)


def _markdown(rows: list[dict[str, object]]) -> str:
  lines = [
    "# Diagonal multiplication information width",
    "",
    "The carry MDD has exactly `m` pairwise-distinguishable states. The ",
    "`q upper` column is a constructive exposure bound, not a proven optimum.",
    "",
    "| m | B | MDD states | state bits | internal info bits | q upper | q/B |",
    "|---:|---:|---:|---:|---:|---:|---:|",
  ]
  for row in rows:
    lines.append(
      "| {term_count} | {column_count} | {boundary_state_count} | "
      "{boundary_state_bits} | {internal_information_bits} | "
      "{best_constructive_exposure_upper_bound} | "
      "{exposure_upper_bound_per_column:.3f} |".format(**row)
    )
  lines.extend([
    "",
    "A useful window recurrence requires the exposure column to approach the ",
    "information column. The present product-balance fallback remains roughly ",
    "`m` auxiliaries per column, despite only `ceil(log2(m))` carry bits.",
    "",
  ])
  return "\n".join(lines)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--min-m", type=int, default=2)
  parser.add_argument("--max-m", type=int, default=8)
  parser.add_argument("--max-columns", type=int, default=4)
  parser.add_argument("--output", type=Path, required=True)
  parser.add_argument("--markdown", type=Path)
  args = parser.parse_args()
  if not 1 <= args.min_m <= args.max_m or args.max_columns < 1:
    parser.error("invalid measurement range")
  rows = [
    interior_carry_mdd_measurement(m, columns).as_dict()
    for m in range(args.min_m, args.max_m + 1)
    for columns in range(1, args.max_columns + 1)
  ]
  payload = {
    "format": "cryptoqubo.diagonal-information-width.v1",
    "state_semantics": "carry in 0..m-1",
    "minimality_witness": (
      "zero future populations emit the carry binary expansion, so every "
      "state pair has a distinguishing continuation"
    ),
    "scope": (
      "exact arithmetic carry MDD; QUBO columns are constructive upper "
      "bounds and are not claimed minimal"
    ),
    "measurements": rows,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  if args.markdown is not None:
    args.markdown.parent.mkdir(parents=True, exist_ok=True)
    args.markdown.write_text(_markdown(rows), encoding="utf-8")
  print(args.output)


if __name__ == "__main__":
  main()
