#!/usr/bin/env python3
"""Find exact trade obstructions to uniform complement-paired codebooks."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  find_disjoint_cycle_trade,
  find_disjoint_subcube_trade,
  find_disjoint_three_cycle_trade,
)
from scripts.canonicalize_zero_field_leaf import (
  complement_paired_residue_code,
  decode_fixed_product_minterms,
)


POLICIES = (
  "complement_greedy",
  "complement_lexicographic",
  "complement_reverse_lexicographic",
  "complement_minimum_hamming",
  "complement_maximum_hamming",
)


def audit(modulus: int, cache_path: Path = DEFAULT_MODULAR_CACHE) -> dict:
  entry = load_modular_cache(cache_path).get((modulus, 1, False))
  if entry is None:
    raise ValueError(f"catalog has no target-one leaf at modulus {modulus}")
  if entry[7]:
    raise ValueError("uniform zero-field audit requires zero auxiliaries")
  problem = ExistentialModularMultiplicationProblem(
    modulus, 1, tuple(entry[2]), tuple(entry[3])
  )
  catalog_rows = decode_fixed_product_minterms(
    entry[5], int(entry[0]), int(entry[1])
  )
  catalog_by_semantic: dict[
    tuple[int, int], set[tuple[int, ...]]
  ] = {}
  for row in catalog_rows:
    catalog_by_semantic.setdefault(problem.residues(row), set()).add(row)
  records = []
  left_codes = {
    policy: complement_paired_residue_code(
      modulus, problem.left_basis, policy
    ) for policy in POLICIES
  }
  right_codes = {
    policy: complement_paired_residue_code(
      modulus, problem.right_basis, policy
    ) for policy in POLICIES
  }
  for left_policy in POLICIES:
    for right_policy in POLICIES:
      left = left_codes[left_policy]
      right = right_codes[right_policy]
      codebook = {
        (residue, pow(residue, -1, modulus)):
        left[residue] + right[pow(residue, -1, modulus)]
        for residue in range(1, modulus)
      }
      trade = find_disjoint_cycle_trade(
        problem, codebook, cycle_lengths=(2,)
      )
      kind = "cancelling_two_cycles" if trade is not None else None
      if trade is None:
        trade = find_disjoint_subcube_trade(problem, codebook)
        kind = "three_cube" if trade is not None else None
      if trade is None:
        trade = find_disjoint_three_cycle_trade(problem, codebook)
        kind = "cancelling_three_cycles" if trade is not None else None
      selected = set(codebook.values())
      overlap = selected & set(catalog_rows)
      record = {
        "left_policy": left_policy,
        "right_policy": right_policy,
        "selected_rows": len(selected),
        "catalog_zero_overlap": len(overlap),
        "catalog_zero_mismatched_semantics": [
          list(semantic) for semantic, row in sorted(codebook.items())
          if row not in catalog_by_semantic.get(semantic, ())
        ],
        "exact_trade_found": trade is not None,
        "trade_kind": kind,
      }
      if trade is not None:
        record["trade"] = {
          "zero_semantics": [
            list(problem.residues(row)) for row in trade.zero_rows
          ],
          "invalid_semantics": [
            list(problem.residues(row)) for row in trade.invalid_rows
          ],
          "zero_rows": [list(row) for row in trade.zero_rows],
          "invalid_rows": [list(row) for row in trade.invalid_rows],
          "conclusion": (
            "identical degree-at-most-two feature sums prove this fixed "
            "codebook infeasible for every quadratic coefficient vector"
          ),
        }
      records.append(record)
  return {
    "analysis": "uniform complement-paired codebook exact-trade audit",
    "modulus": modulus,
    "target": 1,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "records": records,
    "ordered_policy_pairs": len(records),
    "all_policies_exactly_excluded": all(
      record["exact_trade_found"] for record in records
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  result = audit(args.modulus, args.cache)
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
