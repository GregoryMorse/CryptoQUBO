#!/usr/bin/env python3
"""Extract one score-best verified certificate per modulus from a tree."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def score(node: dict) -> tuple:
  coefficients = tuple(map(int, node["coefficients"]))
  return (
    int(node["total_variables"]),
    max(map(abs, coefficients), default=0),
    node["left_basis"] != node["right_basis"],
    sum(value != 0 for value in coefficients),
    sum(map(abs, coefficients)),
    node["id"],
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("tree", type=Path)
  parser.add_argument("--output-dir", type=Path, required=True)
  parser.add_argument("--minimum-modulus", type=int, default=2)
  parser.add_argument("--maximum-modulus", type=int, default=128)
  args = parser.parse_args()

  source = json.loads(args.tree.read_text(encoding="utf-8"))
  by_modulus = {}
  for node in source.get("nodes", ()):
    modulus = int(node["modulus"])
    if not args.minimum_modulus <= modulus <= args.maximum_modulus:
      continue
    previous = by_modulus.get(modulus)
    if previous is None or score(node) < score(previous):
      by_modulus[modulus] = node
  args.output_dir.mkdir(parents=True, exist_ok=True)
  written = []
  for modulus, node in sorted(by_modulus.items()):
    payload = dict(node)
    payload.update(status="sat", relation="fixed_product", target=1)
    path = args.output_dir / f"n{modulus}-k1.json"
    temporary = path.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)
    written.append(str(path))
  print(json.dumps({"count": len(written), "files": written}, indent=2))


if __name__ == "__main__":
  main()
