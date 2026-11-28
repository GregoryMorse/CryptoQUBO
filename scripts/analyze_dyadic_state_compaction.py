#!/usr/bin/env python3
"""Measure affine redundancy in the verified dyadic majority-state ladder."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.derive_dyadic_compact_state_lift import (
  greedily_compact_state_basis,
)
from scripts.derive_dyadic_quadratic_gate_lift import _base, lift


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--maximum-exponent", type=int, default=14)
  parser.add_argument("--maximum-cells-per-lift", type=int, default=7)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  exponent, offset, signals = _base()
  records = []
  while exponent < args.maximum_exponent:
    exponent, offset, signals, lift_record = lift(
      exponent, offset, signals, args.maximum_cells_per_lift,
    )
    compact_offset, compact, removed = greedily_compact_state_basis(
      exponent, signals,
    )
    record = {
      "exponent": exponent,
      "expanded_states": sum(s.kind != "input" for s in signals),
      "compact_states": sum(s.kind != "input" for s in compact),
      "expanded_radix_variables": lift_record["radix_variables"],
      "compact_radix_variables": 2 * (exponent - 1) + sum(
        s.kind != "input" for s in compact
      ),
      "removed": list(removed),
      "compact_offset": compact_offset,
      "compact_signals": [
        {"name": s.name, "kind": s.kind, "weight": s.weight}
        for s in compact
      ],
    }
    records.append(record)
    print(json.dumps({k: v for k, v in record.items()
                      if k not in ("removed", "compact_signals")}), flush=True)
  payload = {
    "format": "cryptoqubo.dyadic-state-compaction-audit.v1",
    "records": records,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)


if __name__ == "__main__":
  main()
