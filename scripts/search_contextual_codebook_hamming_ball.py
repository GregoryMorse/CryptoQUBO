#!/usr/bin/env python3
"""Exhaust a contextual-codebook Hamming ball around a canonical base.

One move replaces the selected raw witness on one simultaneous-complement
orbit and forces the complementary witness on its partner fiber.  All raw
representatives other than the base choice are allowed; the catalog is not
used to choose candidates.  Each candidate is decided by the complete
fixed-codebook zero-field LP.
"""

from __future__ import annotations

import argparse
from itertools import combinations, product
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem
from scripts.analyze_contextual_patch_radius import (
  FixedZeroFieldSystem,
  _base_codebook,
  complement_row,
  complement_semantic,
  recognized_trade,
  semantic_orbits,
)


def search(
    modulus: int,
    maximum_radius: int,
    *,
    cache_path: Path = DEFAULT_MODULAR_CACHE,
    left_policy: str = "complement_reverse_lexicographic",
    right_policy: str = "complement_reverse_lexicographic",
) -> dict:
  if maximum_radius < 0:
    raise ValueError("maximum radius must be nonnegative")
  entry = load_modular_cache(cache_path).get((modulus, 1, False))
  if entry is None:
    raise ValueError(f"catalog has no target-one leaf at modulus {modulus}")
  if entry[7]:
    raise ValueError("zero-field Hamming search requires zero auxiliaries")
  problem = ExistentialModularMultiplicationProblem(
    modulus, 1, tuple(entry[2]), tuple(entry[3])
  )
  groups = problem.semantic_groups()
  base = _base_codebook(problem, left_policy, right_policy)
  system = FixedZeroFieldSystem(problem)
  system.validate_codebook(base)
  orbits = semantic_orbits(set(groups), modulus)
  anchors = tuple(orbit[0] for orbit in orbits)
  alternatives = {
    anchor: tuple(row for row in groups[anchor] if row != base[anchor])
    for anchor in anchors
  }
  movable = tuple(
    anchor for anchor in anchors if alternatives[anchor]
  )

  radius_candidate_counts = []
  for radius in range(min(maximum_radius, len(movable)) + 1):
    count = 0
    for chosen in combinations(movable, radius):
      multiplicity = 1
      for anchor in chosen:
        multiplicity *= len(alternatives[anchor])
      count += multiplicity
    radius_candidate_counts.append(count)

  started = time.monotonic()
  tested = 0
  status_counts: dict[int, int] = {}
  completed_radii = []
  feasible = None
  for radius, expected in enumerate(radius_candidate_counts):
    radius_tested = 0
    for chosen in combinations(movable, radius):
      for rows in product(*(alternatives[anchor] for anchor in chosen)):
        candidate = dict(base)
        for anchor, row in zip(chosen, rows):
          candidate[anchor] = row
          partner = complement_semantic(anchor, modulus)
          candidate[partner] = complement_row(row)
        solved = system.solve(candidate)
        tested += 1
        radius_tested += 1
        status_counts[solved.status] = status_counts.get(solved.status, 0) + 1
        if solved.success:
          feasible = (radius, chosen, rows, candidate, solved)
          break
      if feasible is not None:
        break
    if feasible is not None:
      break
    if radius_tested != expected:
      raise AssertionError("Hamming-radius enumeration count mismatch")
    completed_radii.append(radius)
    print(json.dumps({
      "modulus": modulus,
      "completed_radius": radius,
      "radius_candidates": radius_tested,
      "total_tested": tested,
      "seconds": round(time.monotonic() - started, 3),
    }), flush=True)

  result = {
    "analysis": "unrestricted contextual complement-orbit Hamming ball",
    "modulus": modulus,
    "target": 1,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "variable_count": problem.n,
    "base_left_policy": left_policy,
    "base_right_policy": right_policy,
    "complement_orbits": len(orbits),
    "movable_orbits": len(movable),
    "representative_multiplicity_histogram": {
      str(multiplicity): sum(
        len(groups[anchor]) == multiplicity for anchor in anchors
      )
      for multiplicity in sorted({len(groups[anchor]) for anchor in anchors})
    },
    "maximum_radius": maximum_radius,
    "radius_candidate_counts": radius_candidate_counts,
    "completed_infeasible_radii": completed_radii,
    "candidates_tested": tested,
    "solver_status_counts": {
      str(status): count for status, count in sorted(status_counts.items())
    },
    "feasible": feasible is not None,
    "minimum_feasible_radius_within_search": (
      None if feasible is None else feasible[0]
    ),
    "scope": (
      "Catalog-independent candidate enumeration around one p-specific base; "
      "LP infeasibility outcomes are numerical unless accompanied by separate "
      "rational Farkas certificates."
    ),
    "seconds": round(time.monotonic() - started, 3),
  }
  if feasible is not None:
    radius, chosen, rows, candidate, solved = feasible
    final_kind, final_trade = recognized_trade(problem, candidate)
    result.update({
      "changed_anchors": [list(anchor) for anchor in chosen],
      "changed_rows": [list(row) for row in rows],
      "selected_codebook": [
        {"semantic": list(semantic), "row": list(candidate[semantic])}
        for semantic in sorted(candidate)
      ],
      "recognized_trade_after_patch": (
        None if final_trade is None else final_kind
      ),
      "exact_integer_certificate": system.exact_integer_certificate(
        candidate, solved.x
      ),
    })
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("maximum_radius", type=int)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument(
    "--left-policy", default="complement_reverse_lexicographic"
  )
  parser.add_argument(
    "--right-policy", default="complement_reverse_lexicographic"
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  result = search(
    args.modulus,
    args.maximum_radius,
    cache_path=args.cache,
    left_policy=args.left_policy,
    right_policy=args.right_policy,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps(result, indent=2) + "\n", encoding="utf-8"
  )
  print(json.dumps({
    "modulus": args.modulus,
    "maximum_radius": args.maximum_radius,
    "feasible": result["feasible"],
    "minimum_radius": result["minimum_feasible_radius_within_search"],
    "tested": result["candidates_tested"],
    "seconds": result["seconds"],
    "output": str(args.output),
  }))


if __name__ == "__main__":
  main()
