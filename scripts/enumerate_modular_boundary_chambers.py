#!/usr/bin/env python3
"""Enumerate all arithmetic-boundary state labelings of an inverse leaf."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.arithmetic_boundary_chambers import (
  central_arrangement_region_bound,
  enumerate_central_chambers,
  exact_central_arrangement_region_count,
  modular_inverse_boundary_points,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--no-verify", action="store_true")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  points = modular_inverse_boundary_points(int(args.modulus))
  masks = enumerate_central_chambers(points, verify=not args.no_verify)
  exact_count = exact_central_arrangement_region_count(points)
  payload = {
    "format": "cryptoqubo.modular-boundary-chambers.v1",
    "modulus": int(args.modulus),
    "boundary_dimension": 4,
    "valid_rows": len(points),
    "general_position_upper_bound": central_arrangement_region_bound(
      len(points), 4
    ),
    "exact_region_count": exact_count,
    "chamber_count": len(masks),
    "state_masks_hex": tuple(hex(mask) for mask in masks),
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(json.dumps({
    key: payload[key] for key in (
      "modulus", "valid_rows", "general_position_upper_bound", "chamber_count"
    )
  }))


if __name__ == "__main__":
  main()
