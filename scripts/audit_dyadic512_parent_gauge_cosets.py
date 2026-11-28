#!/usr/bin/env python3
"""Prove which Hensel carry classes are reached by safe parent gauges."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.scan_dyadic512_hensel_state_shells import (
  CATALOG, affine_shell_representatives, gauged_catalog_rows, inherited_rows,
)


def safe_complement_masks(source_modulus: int) -> tuple[int, ...]:
  entries = json.loads(CATALOG.read_text(encoding="utf-8"))["entries"]
  entry = next(
    row for row in entries
    if int(row["modulus"]) == source_modulus and int(row["target"]) == 1
  )
  variables = len(entry["left_basis"]) + len(entry["right_basis"])
  fixed = (0, len(entry["left_basis"]))
  free = tuple(index for index in range(variables) if index not in fixed)
  coefficients = tuple(map(int, entry["coefficients"]))
  linear = coefficients[:variables]
  pairs = [[0] * variables for _ in range(variables)]
  position = variables
  for first in range(variables):
    for second in range(first + 1, variables):
      pairs[first][second] = pairs[second][first] = coefficients[position]
      position += 1
  constant = coefficients[position]
  safe = []
  for mask in range(1 << len(free)):
    flips = [0] * variables
    for bit, coordinate in enumerate(free):
      flips[coordinate] = (mask >> bit) & 1
    transformed_constant = (
      constant
      + sum(linear[index] * flips[index] for index in range(variables))
      + sum(
        pairs[first][second] * flips[first] * flips[second]
        for first in range(variables)
        for second in range(first + 1, variables)
      )
    )
    transformed_linear = tuple(
      (1 - 2 * flips[index]) * (
        linear[index]
        + sum(
          pairs[index][other] * flips[other]
          for other in range(variables) if other != index
        )
      )
      for index in range(variables)
    )
    if max(
        abs(transformed_constant), *map(abs, transformed_linear),
        *(abs(pairs[first][second])
          for first in range(variables)
          for second in range(first + 1, variables)),
    ) <= 2:
      safe.append(mask)
  return tuple(safe)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--source-modulus", type=int, default=256)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  rows, _carries = inherited_rows(args.source_modulus)
  shells = tuple(affine_shell_representatives(rows))
  full = (1 << len(rows)) - 1
  safe = safe_complement_masks(args.source_modulus)
  cosets: dict[int, int] = {}
  gauges = 0
  for mask in safe:
    for scale in range(1, args.source_modulus, 2):
      _rows, carries = gauged_catalog_rows(args.source_modulus, scale, mask)
      carry_mask = sum(value << index for index, value in enumerate(carries))
      representative = min(
        min(carry_mask ^ shell, carry_mask ^ shell ^ full)
        for shell in shells
      )
      cosets[representative] = cosets.get(representative, 0) + 1
      gauges += 1
  result = {
    "format": "cryptoqubo.dyadic-parent-gauge-cosets.v1",
    "source_modulus": args.source_modulus,
    "safe_complement_masks": list(safe),
    "safe_complement_count": len(safe),
    "unit_scales": args.source_modulus // 2,
    "gauges": gauges,
    "affine_shells": len(shells),
    "carry_cosets": len(cosets),
    "coset_populations": [
      {"representative": int(key), "gauges": value}
      for key, value in sorted(cosets.items())
    ],
    "interpretation": (
      "one carry coset means paired unit scaling and every Boolean "
      "complement that preserves max-Q=2 add no new exposed-state class"
    ),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    key: result[key] for key in (
      "safe_complement_count", "unit_scales", "gauges", "affine_shells",
      "carry_cosets",
    )
  }, indent=2))


if __name__ == "__main__":
  main()
