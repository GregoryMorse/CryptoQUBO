#!/usr/bin/env python3
"""Audit verified leaves against the lifted one/two-parent radix grammar."""

from __future__ import annotations

import argparse
from collections import defaultdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import is_prime_power_modulus, load_modular_cache


def canonical_basis(values):
  return tuple(sorted(map(int, values)))


def operand_matches_parent(target_values, parent_modulus: int, parent_basis):
  if len(target_values) != len(parent_basis):
    return False
  reduced = tuple(sorted(int(value) % parent_modulus for value in target_values))
  return 0 not in reduced and reduced == canonical_basis(
    int(value) % parent_modulus for value in parent_basis
  )


def operand_decompositions(
    target_basis, linked_operands, maximum_parents=2,
    maximum_free_digits=1,
):
  """Return every lifted-parent decomposition plus zero/one free digit."""
  target = canonical_basis(target_basis)
  width = len(target)
  matches = defaultdict(list)
  for mask in range(1, 1 << width):
    values = tuple(target[index] for index in range(width) if mask >> index & 1)
    for parent in linked_operands:
      if operand_matches_parent(
          values, int(parent["modulus"]), parent["basis"],
      ):
        matches[mask].append({
          "modulus": int(parent["modulus"]),
          "leaf": parent["leaf"], "side": parent["side"],
          "source_basis": list(map(int, parent["basis"])),
          "lifted_basis": list(values),
        })
  full = (1 << width) - 1
  results = []

  def parent_covers(remainder, slots, minimum_mask=1):
    covers = []
    if remainder >= minimum_mask:
      covers.extend([parent] for parent in matches.get(remainder, ()))
    if slots <= 1:
      return covers
    submask = (remainder - 1) & remainder
    while submask:
      if submask >= minimum_mask and matches.get(submask):
        complement = remainder ^ submask
        for rest in parent_covers(complement, slots - 1, submask + 1):
          for parent in matches[submask]:
            covers.append([parent, *rest])
      submask = (submask - 1) & remainder
    return covers

  optional_masks = tuple(
    mask for mask in range(1 << width)
    if mask.bit_count() <= maximum_free_digits
  )
  for digit_mask in optional_masks:
    remainder = full ^ digit_mask
    if not remainder:
      continue
    for parents in parent_covers(remainder, maximum_parents):
      additions = [
        target[index] for index in range(width) if digit_mask >> index & 1
      ]
      results.append({
        "parents": sorted(parents, key=lambda row: (
          row["modulus"], row["source_basis"], row["leaf"], row["side"],
          row["lifted_basis"],
        )),
        "addition": (
          additions[0] if len(additions) == 1 else 0 if not additions else None
        ),
        "additions": additions,
      })
  unique = {}
  for row in results:
    key = json.dumps(row, sort_keys=True, separators=(",", ":"))
    unique[key] = row
  return tuple(unique[key] for key in sorted(unique))


def load_leaves(paths):
  leaves = {}
  for path in paths:
    for (modulus, target, square), entry in load_modular_cache(path).items():
      if square or target != 1 or entry[7]:
        continue
      key = (
        int(modulus), canonical_basis(entry[2]), canonical_basis(entry[3]),
      )
      coefficients = tuple(map(int, entry[6]))
      row = {
        "id": f"n{modulus}:{','.join(map(str,key[1]))}|{','.join(map(str,key[2]))}",
        "modulus": int(modulus), "left_basis": list(key[1]),
        "right_basis": list(key[2]),
        "max_abs_coefficient": max(map(abs, coefficients), default=0),
        "source": str(path),
      }
      previous = leaves.get(key)
      if previous is None or row["max_abs_coefficient"] < previous["max_abs_coefficient"]:
        leaves[key] = row
  return tuple(sorted(leaves.values(), key=lambda row: (
    row["modulus"], len(row["left_basis"]) + len(row["right_basis"]),
    row["max_abs_coefficient"], row["left_basis"], row["right_basis"],
  )))


def audit(
    paths, maximum_modulus=0, maximum_parents=2, maximum_free_digits=1,
):
  leaves = load_leaves(paths)
  by_modulus = defaultdict(list)
  for leaf in leaves:
    if maximum_modulus and leaf["modulus"] > maximum_modulus:
      continue
    if is_prime_power_modulus(leaf["modulus"]):
      by_modulus[leaf["modulus"]].append(leaf)
  linked_operands = []
  rows = []

  def preferred(rows):
    if not rows:
      return None
    return min(rows, key=lambda row: (
      len(row.get("parents", ())) + len(row.get("additions", ())),
      len(row.get("parents", ())),
      max((parent["modulus"] for parent in row.get("parents", ())), default=0),
      sum(parent["modulus"] for parent in row.get("parents", ())),
      json.dumps(row, sort_keys=True, separators=(",", ":")),
    ))

  for modulus in sorted(by_modulus):
    linked_here = []
    for leaf in by_modulus[modulus]:
      if modulus == 2:
        left = right = ({"parents": [], "addition": 1},)
      else:
        left = operand_decompositions(
          leaf["left_basis"], linked_operands, maximum_parents,
          maximum_free_digits,
        )
        right = operand_decompositions(
          leaf["right_basis"], linked_operands, maximum_parents,
          maximum_free_digits,
        )
      linked = bool(left and right)
      rows.append({
        **leaf, "linked": linked,
        "left_decomposition_count": len(left),
        "right_decomposition_count": len(right),
        "left_example": preferred(left),
        "right_example": preferred(right),
      })
      if linked:
        linked_here.extend((
          {"modulus": modulus, "leaf": leaf["id"], "side": "left",
           "basis": tuple(leaf["left_basis"])},
          {"modulus": modulus, "leaf": leaf["id"], "side": "right",
           "basis": tuple(leaf["right_basis"])},
        ))
    linked_operands.extend(linked_here)
  return {
    "format": "cryptoqubo.lifted-parent-grammar-audit.v1",
    "scope": {
      "targets": "k=1 prime and prime-power zero-auxiliary catalog leaves",
      "maximum_parents_per_operand": maximum_parents,
      "maximum_free_digits_per_operand": maximum_free_digits,
      "independent_congruent_parent_weight_lifts": True,
      "recursive": True,
    },
    "summary": {
      "leaves": len(rows),
      "linked": sum(row["linked"] for row in rows),
      "unlinked": sum(not row["linked"] for row in rows),
      "frontier": max((row["modulus"] for row in rows if row["linked"]), default=0),
    },
    "leaves": rows,
  }


def format_decomposition(row):
  if row is None:
    return "unlinked"
  parents = row.get("parents", ())
  parts = [
    "lift_{modulus}({source}->{lifted})".format(
      modulus=parent["modulus"],
      source=tuple(parent["source_basis"]),
      lifted=tuple(parent["lifted_basis"]),
    )
    for parent in parents
  ]
  additions = row.get("additions")
  if additions is None:
    addition = row.get("addition", 0)
    additions = [] if not addition else [addition]
  parts.extend(f"digit({int(value)})" for value in additions)
  return " + ".join(parts) if parts else "root"


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "--catalog", type=Path, action="append",
    default=[
      ROOT / "sat_qubo/data/qubo_mod_n_eq_k.json",
      ROOT / "sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json",
    ],
  )
  parser.add_argument("--maximum-modulus", type=int, default=128)
  parser.add_argument("--maximum-parents", type=int, default=2)
  parser.add_argument("--maximum-free-digits", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if args.maximum_parents < 1:
    parser.error("maximum parents must be positive")
  if args.maximum_free_digits < 0:
    parser.error("maximum free digits cannot be negative")
  result = audit(
    args.catalog, args.maximum_modulus, args.maximum_parents,
    args.maximum_free_digits,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  text_path = args.output.with_suffix(".txt")
  lines = [
    "# Recursive lifted-parent radix grammar",
    "# Every line references a verified flat certificate in the active cache.",
  ]
  for row in result["leaves"]:
    lines.append(
      f"n={row['modulus']} maxQ={row['max_abs_coefficient']} "
      f"L={tuple(row['left_basis'])} <- {format_decomposition(row['left_example'])} "
      f"R={tuple(row['right_basis'])} <- {format_decomposition(row['right_example'])}"
    )
  temporary_text = text_path.with_suffix(text_path.suffix + ".tmp")
  temporary_text.write_text("\n".join(lines) + "\n", encoding="utf-8")
  temporary_text.replace(text_path)
  print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
  main()
