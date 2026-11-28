#!/usr/bin/env python3
"""Export a direct one-digit dyadic parent -> child radix frontier."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.scan_catalog_parent_chart_extensions import extension_edges
from scripts.construct_minimum_modular_feasibility_tree import (
  _covering_extensions,
  basis_profile,
  congruent_parent_lifts,
)


def write(path: Path, payload) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--catalog", type=Path, default=(
    ROOT / "sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json"
  ))
  parser.add_argument("--left-output", type=Path, required=True)
  parser.add_argument("--right-output", type=Path, required=True)
  parser.add_argument("--parent-modulus", type=int, default=256)
  parser.add_argument("--target-modulus", type=int, default=512)
  parser.add_argument(
    "--left-width", type=int, default=0,
    help="target left width (default: parent width plus one)",
  )
  parser.add_argument(
    "--right-width", type=int, default=0,
    help="target right width (default: parent width plus one)",
  )
  parser.add_argument(
    "--compact-width19-lifts", action="store_true",
    help=(
      "enumerate every congruent lift of the active modulus-256 operands, "
      "retaining exactly the 10+9 coverage-valid target radices"
    ),
  )
  parser.add_argument(
    "--operand-limit", type=int, default=0,
    help="optional profile-ranked limit per operand side (0 keeps all)",
  )
  args = parser.parse_args()
  if args.compact_width19_lifts:
    sources = [
      entry for entry in json.loads(args.catalog.read_text(encoding="utf-8"))["entries"]
      if entry.get("relation") == "fixed_product"
      and int(entry.get("modulus", -1)) == args.parent_modulus
      and int(entry.get("target", -1)) == 1
      and not entry.get("auxiliary_one_sets")
    ]
    if len(sources) != 1:
      raise ValueError(
        "expected exactly one active zero-auxiliary parent leaf at "
        f"n={args.parent_modulus}"
      )
    source = sources[0]
    left_width = args.left_width or len(source["left_basis"]) + 1
    right_width = args.right_width or len(source["right_basis"]) + 1
    left = {
      tuple(option)
      for lifted in congruent_parent_lifts(
        source["left_basis"], args.parent_modulus, args.target_modulus,
      )
      for option, _addition in _covering_extensions(
        lifted, args.target_modulus, left_width,
      )
      if len(option) == left_width
    }
    right = {
      tuple(option)
      for lifted in congruent_parent_lifts(
        source["right_basis"], args.parent_modulus, args.target_modulus,
      )
      for option, _addition in _covering_extensions(
        lifted, args.target_modulus, right_width,
      )
      if len(option) == right_width
    }
    left = sorted(left, key=lambda basis: (
      basis_profile(args.target_modulus, basis), basis,
    ))
    right = sorted(right, key=lambda basis: (
      basis_profile(args.target_modulus, basis), basis,
    ))
    if args.operand_limit:
      def spread(rows):
        if len(rows) <= args.operand_limit:
          return rows
        if args.operand_limit == 1:
          return rows[:1]
        indices = {
          round(index * (len(rows) - 1) / (args.operand_limit - 1))
          for index in range(args.operand_limit)
        }
        return [rows[index] for index in sorted(indices)]
      left = spread(left)
      right = spread(right)
    product_size = len(left) * len(right)
  else:
    total_width = args.left_width + args.right_width
    if not total_width:
      total_width = 20
    edges = extension_edges(
      args.catalog, args.target_modulus, total_width, args.parent_modulus,
    )
    left = sorted({tuple(edge["left_basis"]) for edge in edges})
    right = sorted({tuple(edge["right_basis"]) for edge in edges})
    expected = {
      (tuple(edge["left_basis"]), tuple(edge["right_basis"]))
      for edge in edges
    }
    product = {(l, r) for l in left for r in right}
    if product != expected:
      raise AssertionError("one-digit edge set is not a Cartesian radix family")
    product_size = len(product)
  write(args.left_output, [list(basis) for basis in left])
  write(args.right_output, [list(basis) for basis in right])
  print(json.dumps({
    "left_bases": len(left), "right_bases": len(right),
    "pairs": product_size,
    "widths": sorted({(len(l), len(r)) for l in left for r in right}),
    "compact_width19_lifts": args.compact_width19_lifts,
  }, indent=2))


if __name__ == "__main__":
  main()
