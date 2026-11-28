#!/usr/bin/env python3
"""Generate an alternate dyadic inverse chart from redundant radix words.

Each odd residue of the compact modulus-256 catalog radix has exactly two
left words and its inverse has exactly two right words.  This tool chooses
one word on each side using small Boolean selector functions of the odd
residue index.  The result is a candidate parent chart, not a QUBO
certificate; coefficient feasibility must be checked separately.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
CATALOG = ROOT / "sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json"


def selector_bit(spec: str, residue: int) -> int:
  kind, _, tail = spec.partition(":")
  bits = tuple((residue >> (index + 1)) & 1 for index in range(32))
  if kind in {"0", "1"} and not tail:
    return int(kind)
  indices = tuple(map(int, tail.split(","))) if tail else ()
  values = tuple(bits[index] for index in indices)
  if kind == "bit" and len(values) == 1:
    return values[0]
  if kind == "xor" and len(values) >= 2:
    return sum(values) & 1
  if kind == "majority" and len(values) % 2 == 1:
    return int(sum(values) > len(values) // 2)
  raise ValueError(f"invalid selector {spec!r}")


def selector(spec: str, residue: int, cardinality: int) -> int:
  if cardinality == 1:
    return 0
  parts = tuple(spec.split(";"))
  width = (cardinality - 1).bit_length()
  if cardinality != 1 << width or len(parts) != width:
    raise ValueError(
      f"selector {spec!r} needs {width} semicolon-separated output bits"
    )
  return sum(selector_bit(part, residue) << bit for bit, part in enumerate(parts))


def representations(weights: tuple[int, ...], modulus: int):
  result = {residue: [] for residue in range(1, modulus, 2)}
  for word in itertools.product((0, 1), repeat=len(weights)):
    residue = sum(weight * bit for weight, bit in zip(weights, word)) % modulus
    if residue & 1:
      result[residue].append(word)
  return {residue: tuple(sorted(words)) for residue, words in result.items()}


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--left-selector", default="0;0")
  parser.add_argument("--right-selector", default="0")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  entries = json.loads(CATALOG.read_text(encoding="utf-8"))["entries"]
  entry = next(
    row for row in entries
    if int(row["modulus"]) == args.modulus and int(row["target"]) == 1
  )
  left = tuple(map(int, entry["left_basis"]))
  right = tuple(map(int, entry["right_basis"]))
  left_words = representations(left, args.modulus)
  right_words = representations(right, args.modulus)
  cardinalities = {
    "left": sorted({len(words) for words in left_words.values()}),
    "right": sorted({len(words) for words in right_words.values()}),
  }
  if len(cardinalities["left"]) != 1 or len(cardinalities["right"]) != 1:
    raise ValueError(
      f"representation cardinality must be uniform: {cardinalities}"
    )
  left_cardinality = cardinalities["left"][0]
  right_cardinality = cardinalities["right"][0]
  rows = []
  witnesses = []
  for residue in range(1, args.modulus, 2):
    inverse = pow(residue, -1, args.modulus)
    left_word = left_words[residue][selector(
      args.left_selector, residue, left_cardinality,
    )]
    right_word = right_words[inverse][selector(
      args.right_selector, inverse, right_cardinality,
    )]
    row = (*left_word, *right_word)
    rows.append(list(row))
    witnesses.append([[residue, inverse], list(row), []])
  payload = {
    "format": "cryptoqubo.dyadic-selector-parent.v1",
    "status": "candidate",
    "modulus": args.modulus,
    "target": 1,
    "left_basis": list(left),
    "right_basis": list(right),
    "left_selector": args.left_selector,
    "right_selector": args.right_selector,
    "zero_rows": rows,
    "candidate_zero_witnesses": witnesses,
    "representation_cardinalities": cardinalities,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "output": str(args.output),
    "modulus": args.modulus,
    "selectors": [args.left_selector, args.right_selector],
    "rows": len(rows),
  }))


if __name__ == "__main__":
  main()
