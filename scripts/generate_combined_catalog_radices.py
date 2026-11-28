#!/usr/bin/env python3
"""Generate target radices from one or two earlier max-Q2 catalog bases.

The source modulus labels are used only as provenance and ranking information.
Every concatenated basis is reinterpreted modulo the target and retained only
if it covers all residues required by ``xy=1``.  An optional single nonzero
target digit may be appended.  Coordinate permutations are canonicalized by
sorting, while algebraically unsafe unit scalings are not quotiented.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import itertools
import json
import math
from pathlib import Path


def subset_residues(weights, modulus: int) -> set[int]:
  values = {0}
  for weight in weights:
    values |= {(value + int(weight)) % modulus for value in tuple(values)}
  return values


def atomic_json(path: Path, payload) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("target", type=int)
  parser.add_argument(
    "--catalog", type=Path,
    default=Path("sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json"),
  )
  parser.add_argument("--maximum-width", type=int, default=9)
  parser.add_argument(
    "--append", choices=("none", "optional", "required"), default="optional",
  )
  parser.add_argument(
    "--blocks", choices=("one", "two", "both"), default="both",
    help="use one source radix, two concatenated source radices, or both",
  )
  parser.add_argument("--output-dir", type=Path, required=True)
  args = parser.parse_args()
  if args.target < 3 or args.maximum_width < 1:
    parser.error("invalid target or width")

  payload = json.loads(args.catalog.read_text(encoding="utf-8"))
  sources = []
  for entry in payload["entries"]:
    modulus = int(entry["modulus"])
    target = entry.get("target", 1)
    if (
        entry.get("relation", "fixed_product") != "fixed_product"
        or target is None
        or modulus >= args.target
        or int(target) != 1
    ):
      continue
    for side in ("left_basis", "right_basis"):
      basis = tuple(map(int, entry[side]))
      sources.append({
        "modulus": modulus, "side": side.removesuffix("_basis"),
        "basis": basis,
      })
  # Equal source blocks are interchangeable.  Retain their distinct
  # provenance routes but generate each unordered block pair once.
  records: dict[tuple[int, ...], dict] = {}
  rejected_label_span = 0
  rejected_coverage = 0
  considered = 0
  if args.blocks in {"one", "both"}:
    for first in sources:
      combined = tuple(sorted(
        weight % args.target for weight in first["basis"]
      ))
      additions = [None]
      if args.append in {"optional", "required"}:
        additions.extend(range(1, args.target))
      if args.append == "required":
        additions = additions[1:]
      for addition in additions:
        effective_addition = 0 if addition is None else int(addition)
        if first["modulus"] + effective_addition < args.target:
          rejected_label_span += 1
          continue
        basis = (
          combined if addition is None
          else tuple(sorted(combined + (int(addition),)))
        )
        if len(basis) > args.maximum_width:
          continue
        considered += 1
        required = {
          residue for residue in range(args.target)
          if math.gcd(residue, args.target) == 1
        }
        coverage = subset_residues(basis, args.target)
        if not required <= coverage:
          rejected_coverage += 1
          continue
        route = {
          "block_count": 1,
          "first_modulus": first["modulus"],
          "first_side": first["side"],
          "second_modulus": None,
          "second_side": None,
          "source_modulus_sum": first["modulus"],
          "addition": addition,
        }
        record = records.setdefault(basis, {
          "basis": list(basis), "width": len(basis),
          "covers_all_target_residues": len(coverage) == args.target,
          "routes": [],
        })
        record["routes"].append(route)

  if args.blocks in {"two", "both"}:
    source_pairs = (
      (first, second)
      for first_index, first in enumerate(sources)
      for second in sources[first_index:]
    )
    for first, second in source_pairs:
      combined = tuple(sorted(
        tuple(weight % args.target for weight in first["basis"])
        + tuple(weight % args.target for weight in second["basis"])
      ))
      additions = [None]
      if args.append in {"optional", "required"}:
        additions.extend(range(1, args.target))
      if args.append == "required":
        additions = additions[1:]
      for addition in additions:
        effective_addition = 0 if addition is None else int(addition)
        # Compact block-combination grammar proposed for target n: the two
        # source modulus labels, plus at most one appended digit, must reach
        # the target.  Wrapped source radices still require the exact residue
        # coverage check below; this inequality is generation, not proof.
        if (
            first["modulus"] + second["modulus"] + effective_addition
            < args.target
        ):
          rejected_label_span += 1
          continue
        basis = (
          combined if addition is None
          else tuple(sorted(combined + (int(addition),)))
        )
        if len(basis) > args.maximum_width:
          continue
        considered += 1
        required = {
          residue for residue in range(args.target)
          if math.gcd(residue, args.target) == 1
        }
        coverage = subset_residues(basis, args.target)
        if not required <= coverage:
          rejected_coverage += 1
          continue
        route = {
          "block_count": 2,
          "first_modulus": first["modulus"],
          "first_side": first["side"],
          "second_modulus": second["modulus"],
          "second_side": second["side"],
          "source_modulus_sum": first["modulus"] + second["modulus"],
          "addition": addition,
        }
        record = records.setdefault(basis, {
          "basis": list(basis), "width": len(basis),
          "covers_all_target_residues": len(coverage) == args.target,
          "routes": [],
        })
        record["routes"].append(route)

  ordered = sorted(records.values(), key=lambda row: (
    row["width"],
    -max(route["source_modulus_sum"] for route in row["routes"]),
    min(route["addition"] is not None for route in row["routes"]),
    row["basis"],
  ))
  by_width = Counter(row["width"] for row in ordered)
  high_sum = Counter()
  for row in ordered:
    if any(route["source_modulus_sum"] >= args.target for route in row["routes"]):
      high_sum[row["width"]] += 1
  args.output_dir.mkdir(parents=True, exist_ok=True)
  for width in sorted(by_width):
    atomic_json(
      args.output_dir / f"bases_width_{width}.json",
      [row["basis"] for row in ordered if row["width"] == width],
    )
  atomic_json(args.output_dir / "manifest.json", {
    "format": "cryptoqubo.combined-catalog-radices.v1",
    "target": args.target, "source_catalog": str(args.catalog),
    "append_policy": args.append, "block_policy": args.blocks,
    "maximum_width": args.maximum_width,
    "source_block_count": len(sources), "considered_routes": considered,
    "label_span_rejects": rejected_label_span,
    "coverage_rejects": rejected_coverage,
    "unique_basis_count": len(ordered),
    "basis_count_by_width": dict(sorted(by_width.items())),
    "source_sum_at_least_target_by_width": dict(sorted(high_sum.items())),
    "records": ordered,
  })
  print(json.dumps({
    "target": args.target, "source_block_count": len(sources),
    "considered_routes": considered,
    "label_span_rejects": rejected_label_span,
    "coverage_rejects": rejected_coverage,
    "unique_basis_count": len(ordered),
    "basis_count_by_width": dict(sorted(by_width.items())),
    "source_sum_at_least_target_by_width": dict(sorted(high_sum.items())),
  }, indent=2))


if __name__ == "__main__":
  main()
