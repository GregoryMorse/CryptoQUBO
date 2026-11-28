#!/usr/bin/env python3
"""Compile any symmetric Boolean gate at a requested coefficient cap."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.symmetric_gate_technology import best_symmetric_gate_cell


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("input_count", type=int)
  parser.add_argument(
    "--accepted", required=True,
    help="comma-separated accepted popcounts; use an empty string for none",
  )
  parser.add_argument("--cap", type=int, default=2)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  accepted = tuple(
    int(value) for value in args.accepted.split(",") if value.strip()
  )
  cell = best_symmetric_gate_cell(
    args.input_count, accepted, args.cap,
  )
  if cell is None:
    payload = {
      "status": "unknown",
      "input_count": args.input_count,
      "accepted_weights": list(accepted),
      "coefficient_cap": args.cap,
      "message": "no catalog or solver-free construction at this cap",
    }
  else:
    payload = {
      "format": "cryptoqubo.symmetric-gate-technology-cell.v1",
      "status": "sat",
      "verified": cell.verify(),
      "input_count": cell.input_count,
      "accepted_weights": list(cell.accepted_weights),
      "coefficient_cap": cell.coefficient_cap,
      "auxiliary_count": cell.auxiliary_count,
      "physical_output_cost": cell.physical_output_cost,
      "input_complements": list(cell.input_complements),
      "output_complement": cell.output_complement,
      "selector_values": list(cell.selector_values),
      "maximum_absolute_coefficient": cell.maximum_absolute_coefficient,
      "nonzero_coefficients": cell.nonzero_coefficients,
      "l1_norm": cell.l1_norm,
      "minimum_auxiliary_proven_within_symmetric_model": (
        cell.minimum_auxiliary_proven_within_symmetric_model
      ),
      "coefficient_order": (
        "constant, linear, lexicographic quadratic pairs over "
        "inputs, output, auxiliaries"
      ),
      "coefficients": list(cell.coefficients),
      "source": cell.source,
    }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(args.output.suffix + ".tmp")
    temporary.write_text(rendered, encoding="utf-8")
    temporary.replace(args.output)
  print(rendered, end="")


if __name__ == "__main__":
  main()
