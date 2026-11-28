#!/usr/bin/env python3
"""Generate ranked input-radix representatives for modular-square scans."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.scan_modular_square_bases import ranked_bases


def canonical_input_basis(
    modulus: int, basis: tuple[int, ...]
) -> tuple[int, ...]:
  """Canonicalize input scaling; the complete output family absorbs u^2."""
  return min(
    tuple(sorted(unit * weight % modulus for weight in basis))
    for unit in range(1, modulus)
    if math.gcd(unit, modulus) == 1
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("width", type=int)
  parser.add_argument("output", type=Path)
  parser.add_argument("--limit", type=int, default=0)
  parser.add_argument("--preferred-total", type=int)
  args = parser.parse_args()

  ranked, enumerated, truncated = ranked_bases(
    args.modulus,
    args.width,
    set(range(args.modulus)),
    0,
    None,
    preferred_total=args.preferred_total,
  )
  representatives = {}
  for item in ranked:
    score, basis, _counts = item
    canonical = canonical_input_basis(args.modulus, basis)
    incumbent = representatives.get(canonical)
    if incumbent is None or item > incumbent:
      representatives[canonical] = item

  ordered = [
    list(item[1])
    for item in sorted(representatives.values(), reverse=True)
  ]
  if args.limit:
    ordered = ordered[:args.limit]
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(ordered, indent=2) + "\n", encoding="utf-8")
  print(
    f"enumerated={enumerated} truncated={truncated} "
    f"unit_orbits={len(representatives)} written={len(ordered)}"
  )


if __name__ == "__main__":
  main()
