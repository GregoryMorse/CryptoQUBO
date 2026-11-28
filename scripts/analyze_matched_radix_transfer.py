#!/usr/bin/env python3
"""Test collision-rule transfer while preserving a radix family.

Literal catalog-to-catalog transfer changes both the modulus and every radix
weight.  This control holds the source prefix fixed and changes only the final
weight by ``target - source``.  Hence the bit coordinates, repeated weights,
and all collisions not involving the final coordinate are literally shared.

The source leaf's induced threshold rules are then applied without refitting.
This is deliberately a stringent constructor test: it reports whether those
rules leave at least one, or exactly one, fixed point in every nonzero inverse
fiber of the target prime.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from itertools import combinations, product
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache

from analyze_collision_rewrite_scaling import is_sink, threshold_rules


TERMINAL_SHIFT_CASES = ((43, 47), (47, 43), (59, 61), (61, 59), (79, 83))
EXACT_BASIS_CASES = ((47, 43), (61, 59), (67, 61), (71, 67), (73, 71), (79, 73))


def groups(modulus: int, basis: tuple[int, ...]) -> dict[int, tuple[tuple[int, ...], ...]]:
  result: dict[int, list[tuple[int, ...]]] = defaultdict(list)
  for word in product((0, 1), repeat=len(basis)):
    result[sum(bit * weight for bit, weight in zip(word, basis)) % modulus].append(word)
  return {value: tuple(words) for value, words in result.items()}


def collision_masks(grouped: dict[int, tuple[tuple[int, ...], ...]]) -> set[tuple[int, ...]]:
  masks = set()
  for words in grouped.values():
    for first, second in combinations(words, 2):
      masks.add(tuple(a ^ b for a, b in zip(first, second)))
  return masks


def matched_basis(source_basis: tuple[int, ...], source: int, target: int) -> tuple[int, ...]:
  basis = source_basis[:-1] + (source_basis[-1] + target - source,)
  if min(basis) <= 0:
    raise ValueError(f"nonpositive terminal weight in {source}->{target}: {basis}")
  if sum(basis) != target:
    raise ValueError(
      f"matched radix requires complement-closed source sum: sum({basis}) != {target}"
    )
  return basis


def analyze_case(
    source: int,
    target: int,
    source_basis: tuple[int, ...],
    audit: dict,
    control: str,
) -> dict:
  if control == "terminal_shift":
    target_basis = matched_basis(source_basis, source, target)
  elif control == "exact_basis":
    target_basis = source_basis
  else:
    raise ValueError(control)
  source_groups = groups(source, source_basis)
  target_groups = groups(target, target_basis)
  missing_residues = sorted(set(range(target)) - set(target_groups))
  if missing_residues:
    return {
      "source": source,
      "target": target,
      "control": control,
      "source_basis": source_basis,
      "target_basis": target_basis,
      "target_missing_residues": missing_residues,
      "constructor_tested": False,
    }

  left_rules = threshold_rules(audit["left"])
  right_rules = threshold_rules(audit["right"])
  source_masks = collision_masks(source_groups)
  target_masks = collision_masks(target_groups)
  final_coordinate = len(target_basis) - 1
  invariant_source = {mask for mask in source_masks if not mask[final_coordinate]}
  invariant_target = {mask for mask in target_masks if not mask[final_coordinate]}
  if control == "terminal_shift":
    assert invariant_source == invariant_target
  invariant_prefix = invariant_source & invariant_target

  def fixed_point_report(
      selected_left_rules: dict,
      selected_right_rules: dict,
  ) -> dict:
    pair_counts = []
    for left_value in range(1, target):
      right_value = pow(left_value, -1, target)
      fixed = 0
      for left in target_groups[left_value]:
        for right in target_groups[right_value]:
          if (
            is_sink(
              left, target_groups[left_value], right, selected_left_rules,
            )
            and is_sink(
              right, target_groups[right_value], left, selected_right_rules,
            )
          ):
            fixed += 1
      pair_counts.append(fixed)
    distribution = Counter(pair_counts)
    return {
      "left_rules": len(selected_left_rules),
      "right_rules": len(selected_right_rules),
      "fibers_with_any_fixed_point": sum(count > 0 for count in pair_counts),
      "fibers_with_unique_fixed_point": sum(count == 1 for count in pair_counts),
      "minimum_fixed_points": min(pair_counts),
      "maximum_fixed_points": max(pair_counts),
      "mean_fixed_points": sum(pair_counts) / len(pair_counts),
      "fixed_point_count_distribution": dict(sorted(distribution.items())),
    }

  prefix_left_rules = {
    mask: rule for mask, rule in left_rules.items() if mask in invariant_prefix
  }
  prefix_right_rules = {
    mask: rule for mask, rule in right_rules.items() if mask in invariant_prefix
  }
  return {
    "source": source,
    "target": target,
    "control": control,
    "width": len(target_basis),
    "source_basis": source_basis,
    "target_basis": target_basis,
    "changed_coordinate": final_coordinate if control == "terminal_shift" else None,
    "changed_weight": (
      [source_basis[-1], target_basis[-1]] if control == "terminal_shift" else None
    ),
    "target_missing_residues": [],
    "constructor_tested": True,
    "source_collision_masks": len(source_masks),
    "target_collision_masks": len(target_masks),
    "shared_collision_masks": len(source_masks & target_masks),
    "invariant_prefix_collision_masks": len(invariant_prefix),
    "fibers": target - 1,
    "full_source_rule_transfer": fixed_point_report(left_rules, right_rules),
    "invariant_prefix_rule_transfer": fixed_point_report(
      prefix_left_rules, prefix_right_rules,
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "--results", type=Path,
    default=ROOT / "research_results" / "fixed_modular_qubo",
  )
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  entries = load_modular_cache(args.cache)
  cases = []
  for control, controls in (
      ("terminal_shift", TERMINAL_SHIFT_CASES),
      ("exact_basis", EXACT_BASIS_CASES),
  ):
    for source, target in controls:
      entry = entries[(source, 1, False)]
      left_basis, right_basis = tuple(entry[2]), tuple(entry[3])
      if left_basis != right_basis:
        raise ValueError(f"case {source}->{target} requires a symmetric source radix")
      audit_path = args.results / f"p{source}_collision_rewrite_audit_20260804.json"
      audit = json.loads(audit_path.read_text(encoding="utf-8"))
      cases.append(analyze_case(source, target, left_basis, audit, control))

  result = {
    "format": "cryptoqubo.matched-radix-transfer.v1",
    "terminal_shift_control": (
      "source prefix held exactly fixed; terminal weight shifted by target-source; "
      "source threshold rules applied without refitting"
    ),
    "exact_basis_control": (
      "source radix weights held exactly fixed while only the target modulus changes; "
      "source threshold rules applied without refitting"
    ),
    "cases": cases,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(result, indent=2))


if __name__ == "__main__":
  main()
