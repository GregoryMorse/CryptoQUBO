#!/usr/bin/env python3
"""Generate the valuation-transversal dyadic child predicted by 64/128/256."""

from __future__ import annotations

import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def valuation2(value: int) -> int:
  if value <= 0:
    raise ValueError("radix weights must be positive")
  return (value & -value).bit_length() - 1


def profile(basis) -> tuple[int, ...]:
  return tuple(sorted(valuation2(int(value)) for value in basis))


def congruent_lifts(basis, source_modulus: int):
  """Every independent representative w or w+source_modulus."""
  return sorted({
    tuple(sorted(
      int(weight) + source_modulus * bit
      for weight, bit in zip(basis, choices)
    ))
    for choices in product((0, 1), repeat=len(basis))
  })


def spread(rows, limit: int):
  if not limit or len(rows) <= limit:
    return rows
  if limit == 1:
    return rows[:1]
  indices = {
    round(index * (len(rows) - 1) / (limit - 1))
    for index in range(limit)
  }
  return [rows[index] for index in sorted(indices)]


def atomic_json(path: Path, payload) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "--catalog", type=Path,
    default=ROOT / "sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json",
  )
  parser.add_argument("--source-modulus", type=int, required=True)
  parser.add_argument("--operand-limit", type=int, default=0)
  parser.add_argument("--output-dir", type=Path, required=True)
  args = parser.parse_args()
  source = args.source_modulus
  if source < 64 or source & (source - 1):
    parser.error("source modulus must be a power of two at least 64")
  exponent = source.bit_length() - 1
  entries = json.loads(args.catalog.read_text(encoding="utf-8"))["entries"]
  candidates = [
    row for row in entries
    if row.get("relation") == "fixed_product"
    and int(row.get("modulus", -1)) == source
    and int(row.get("target", -1)) == 1
    and not row.get("auxiliary_one_sets")
  ]
  if len(candidates) != 1:
    raise ValueError(f"expected one active zero-auxiliary n={source} leaf")
  parent = candidates[0]
  left_parent = tuple(map(int, parent["left_basis"]))
  right_parent = tuple(map(int, parent["right_basis"]))
  expected_right = tuple(range(exponent))
  expected_left = tuple(range(6)) + tuple(
    value for value in range(6, exponent) for _ in range(2)
  )
  if profile(right_parent) != expected_right:
    raise ValueError(
      f"right parent is not a valuation transversal: {profile(right_parent)}"
    )
  if profile(left_parent) != expected_left:
    raise ValueError(
      f"left parent does not follow the observed state ladder: "
      f"{profile(left_parent)} != {expected_left}"
    )

  left_all = sorted({
    tuple(sorted((*lifted, source, source)))
    for lifted in congruent_lifts(left_parent, source)
  })
  right_all = sorted({
    tuple(sorted((*lifted, source)))
    for lifted in congruent_lifts(right_parent, source)
  })
  target = 2 * source
  target_left_profile = tuple(range(6)) + tuple(
    value for value in range(6, exponent + 1) for _ in range(2)
  )
  target_right_profile = tuple(range(exponent + 1))
  assert all(profile(row) == target_left_profile for row in left_all)
  assert all(profile(row) == target_right_profile for row in right_all)
  left = spread(left_all, args.operand_limit)
  right = spread(right_all, args.operand_limit)
  atomic_json(args.output_dir / "left.json", [list(row) for row in left])
  atomic_json(args.output_dir / "right.json", [list(row) for row in right])
  manifest = {
    "format": "cryptoqubo.dyadic-valuation-lift-family.v1",
    "source_modulus": source, "target_modulus": target,
    "source_left": list(left_parent), "source_right": list(right_parent),
    "rule": (
      "independently lift every source coordinate by 0/source modulus; "
      "append two new top-valuation coordinates on the left and one on the right"
    ),
    "full_left_count": len(left_all), "full_right_count": len(right_all),
    "full_pair_count": len(left_all) * len(right_all),
    "emitted_left_count": len(left), "emitted_right_count": len(right),
    "emitted_pair_count": len(left) * len(right),
    "left_width": len(left_parent) + 2,
    "right_width": len(right_parent) + 1,
    "total_width": len(left_parent) + len(right_parent) + 3,
    "left_valuation_counts": dict(sorted(Counter(target_left_profile).items())),
    "right_valuation_counts": dict(sorted(Counter(target_right_profile).items())),
  }
  atomic_json(args.output_dir / "manifest.json", manifest)
  print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
  main()
