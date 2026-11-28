#!/usr/bin/env python3
"""Measure contextual repair radius around a canonical modular codebook.

This is deliberately a diagnostic, not a codebook generator.  It starts from
an independent complement-paired left/right residue rule, finds its first
exact quadratic trade, and performs two finite experiments:

* exhaust every complement-symmetric reassignment of the fibers named by the
  trade; and
* using a known feasible catalog face as an oracle, find the smallest number
  of complement orbits that must be replaced by their catalog witnesses.

Every candidate is checked by the complete fixed-codebook zero-field LP, not
merely by the current library of recognizable trades.  A feasible floating
solution is rationalized and then verified exactly over the simultaneous-
complement quotient of the Boolean cube.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
from itertools import combinations, product
import json
from math import lcm
from pathlib import Path
import sys
import time
from typing import Mapping, Sequence

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import numpy as np
from scipy.optimize import linprog

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  find_balanced_coordinate_flip_trade,
  find_disjoint_cycle_trade,
  find_disjoint_subcube_trade,
  find_disjoint_three_cycle_trade,
)
from scripts.canonicalize_zero_field_leaf import (
  complement_paired_residue_code,
  decode_fixed_product_minterms,
  spin_features,
)


Semantic = tuple[int, int]
Row = tuple[int, ...]


def complement_semantic(semantic: Semantic, modulus: int) -> Semantic:
  return ((-semantic[0]) % modulus, (-semantic[1]) % modulus)


def complement_row(row: Sequence[int]) -> Row:
  return tuple(1 - int(bit) for bit in row)


def semantic_orbits(
    semantics: Sequence[Semantic] | set[Semantic], modulus: int
) -> tuple[tuple[Semantic, Semantic], ...]:
  remaining = set(semantics)
  result = []
  while remaining:
    semantic = min(remaining)
    partner = complement_semantic(semantic, modulus)
    if partner not in remaining:
      raise ValueError("semantic set is not closed under complement")
    orbit = tuple(sorted((semantic, partner)))
    result.append(orbit)
    remaining.difference_update(orbit)
  return tuple(result)


def recognized_trade(
    problem, codebook, *, include_balanced_coordinate_flip: bool = True
):
  trade = find_disjoint_cycle_trade(
    problem, codebook, cycle_lengths=(2,)
  )
  if trade is not None:
    return "cancelling_two_cycles", trade
  trade = find_disjoint_subcube_trade(problem, codebook)
  if trade is not None:
    return "three_cube", trade
  trade = find_disjoint_three_cycle_trade(problem, codebook)
  if trade is not None:
    return "cancelling_three_cycles", trade
  if include_balanced_coordinate_flip:
    trade = find_balanced_coordinate_flip_trade(problem, codebook)
    if trade is not None:
      return "balanced_coordinate_flip", trade
  return None, None


class FixedZeroFieldSystem:
  """One reusable complete LP matrix for a complement-invariant leaf."""

  def __init__(self, problem: ExistentialModularMultiplicationProblem):
    self.problem = problem
    if (
        sum(problem.left_basis) % problem.modulus
        or sum(problem.right_basis) % problem.modulus
    ):
      raise ValueError("zero-field quotient requires complementing radices")
    self.rows = tuple(
      tuple((word >> index) & 1 for index in range(problem.n))
      for word in range(1 << (problem.n - 1))
    )
    self.features = np.asarray([
      (1,) + spin_features(row) for row in self.rows
    ], dtype=float)
    self.valid = np.asarray([
      problem.is_valid(row) for row in self.rows
    ], dtype=bool)
    self.a_ub = -self.features
    self.b_ub = np.where(self.valid, 0.0, -1.0)
    self.objective = np.zeros(self.features.shape[1], dtype=float)
    self.bounds = [(None, None)] * self.features.shape[1]

  def validate_codebook(self, codebook: Mapping[Semantic, Sequence[int]]):
    groups = self.problem.semantic_groups()
    if set(codebook) != set(groups):
      raise ValueError("codebook must select every valid semantic fiber")
    normalized = {
      semantic: tuple(map(int, row)) for semantic, row in codebook.items()
    }
    for semantic, row in normalized.items():
      if row not in groups[semantic]:
        raise ValueError(f"row is not in semantic fiber {semantic}")
      partner = complement_semantic(semantic, self.problem.modulus)
      if normalized[partner] != complement_row(row):
        raise ValueError("codebook is not closed under global complement")
    return normalized

  def solve(self, codebook: Mapping[Semantic, Sequence[int]]):
    normalized = self.validate_codebook(codebook)
    a_eq = np.asarray([
      (1,) + spin_features(row) for row in normalized.values()
    ], dtype=float)
    return linprog(
      self.objective,
      A_ub=self.a_ub,
      b_ub=self.b_ub,
      A_eq=a_eq,
      b_eq=np.zeros(len(a_eq), dtype=float),
      bounds=self.bounds,
      method="highs",
    )

  def exact_integer_certificate(
      self,
      codebook: Mapping[Semantic, Sequence[int]],
      coefficients: Sequence[float],
      *,
      denominator_limit: int = 1_000_000,
  ) -> dict | None:
    normalized = self.validate_codebook(codebook)
    rationals = [
      Fraction(float(value)).limit_denominator(denominator_limit)
      for value in coefficients
    ]
    scale = 1
    for value in rationals:
      scale = lcm(scale, value.denominator)
    integers = tuple(int(value * scale) for value in rationals)

    def energy(row: Sequence[int]) -> int:
      return sum(
        coefficient * feature
        for coefficient, feature in zip(
          integers, (1,) + spin_features(row)
        )
      )

    selected = tuple(energy(row) for row in normalized.values())
    global_energies = tuple(energy(row) for row in self.rows)
    valid_energies = tuple(
      value for value, valid in zip(global_energies, self.valid) if valid
    )
    invalid_energies = tuple(
      value for value, valid in zip(global_energies, self.valid) if not valid
    )
    if (
        any(selected)
        or min(valid_energies) < 0
        or min(invalid_energies) <= 0
    ):
      return None
    return {
      "coordinate_system": (
        "zero-field Ising: constant followed by J_ij in lexicographic i<j"
      ),
      "integer_coefficients": list(integers),
      "rationalization_scale": scale,
      "maximum_absolute_integer_coefficient": max(map(abs, integers)),
      "selected_energy_values": sorted(set(selected)),
      "minimum_valid_energy": min(valid_energies),
      "minimum_invalid_energy": min(invalid_energies),
      "exactly_verified_quotient_rows": len(self.rows),
    }


def _base_codebook(problem, left_policy: str, right_policy: str):
  left = complement_paired_residue_code(
    problem.modulus, problem.left_basis, left_policy
  )
  right = complement_paired_residue_code(
    problem.modulus, problem.right_basis, right_policy
  )
  return {
    semantic: left[semantic[0]] + right[semantic[1]]
    for semantic in problem.semantic_groups()
  }


def _catalog_codebook(problem, entry):
  rows = decode_fixed_product_minterms(entry[5], entry[0], entry[1])
  result = {}
  for row in rows:
    semantic = problem.residues(row)
    if semantic in result:
      raise ValueError("catalog face has multiple zeros in one semantic fiber")
    result[semantic] = row
  if set(result) != set(problem.semantic_groups()):
    raise ValueError("catalog face is not a complete one-witness codebook")
  return result


def _trade_payload(problem, kind, trade):
  if trade is None:
    return None
  return {
    "kind": kind,
    "zero_semantics": [
      list(problem.residues(row)) for row in trade.zero_rows
    ],
    "invalid_semantics": [
      list(problem.residues(row)) for row in trade.invalid_rows
    ],
    "zero_rows": [list(row) for row in trade.zero_rows],
    "invalid_rows": [list(row) for row in trade.invalid_rows],
  }


def analyze(
    modulus: int,
    *,
    cache_path: Path = DEFAULT_MODULAR_CACHE,
    left_policy: str = "complement_reverse_lexicographic",
    right_policy: str = "complement_reverse_lexicographic",
) -> dict:
  started = time.monotonic()
  entry = load_modular_cache(cache_path).get((modulus, 1, False))
  if entry is None:
    raise ValueError(f"catalog has no target-one leaf at modulus {modulus}")
  if entry[7]:
    raise ValueError("contextual zero-field audit requires zero auxiliaries")
  problem = ExistentialModularMultiplicationProblem(
    modulus, 1, tuple(entry[2]), tuple(entry[3])
  )
  groups = problem.semantic_groups()
  base = _base_codebook(problem, left_policy, right_policy)
  catalog = _catalog_codebook(problem, entry)
  system = FixedZeroFieldSystem(problem)
  system.validate_codebook(base)
  system.validate_codebook(catalog)

  trade_kind, trade = recognized_trade(problem, base)
  if trade is None:
    raise ValueError("base codebook has no recognized trade to repair")
  trade_semantics = {
    problem.residues(row) for row in trade.zero_rows
  }
  local_orbits = semantic_orbits(
    trade_semantics | {
      complement_semantic(semantic, modulus)
      for semantic in trade_semantics
    },
    modulus,
  )
  local_anchors = tuple(orbit[0] for orbit in local_orbits)
  local_status_counts: dict[int, int] = {}
  local_tested = 0
  local_feasible = None
  for choices in product(*(groups[anchor] for anchor in local_anchors)):
    candidate = dict(base)
    for anchor, row in zip(local_anchors, choices):
      candidate[anchor] = row
      candidate[complement_semantic(anchor, modulus)] = complement_row(row)
    solved = system.solve(candidate)
    local_tested += 1
    local_status_counts[solved.status] = (
      local_status_counts.get(solved.status, 0) + 1
    )
    if solved.success:
      local_feasible = (candidate, solved)
      break

  mismatch = {
    semantic for semantic in base if base[semantic] != catalog[semantic]
  }
  mismatch_orbits = semantic_orbits(mismatch, modulus)
  oracle_tested = 0
  oracle_status_counts: dict[int, int] = {}
  oracle_feasible = None
  completed_smaller_radii = []
  for radius in range(len(mismatch_orbits) + 1):
    for chosen in combinations(range(len(mismatch_orbits)), radius):
      candidate = dict(base)
      for orbit_index in chosen:
        for semantic in mismatch_orbits[orbit_index]:
          candidate[semantic] = catalog[semantic]
      solved = system.solve(candidate)
      oracle_tested += 1
      oracle_status_counts[solved.status] = (
        oracle_status_counts.get(solved.status, 0) + 1
      )
      if solved.success:
        oracle_feasible = (chosen, candidate, solved)
        break
    if oracle_feasible is not None:
      break
    completed_smaller_radii.append(radius)

  local_record = {
    "trade_complement_orbits": [
      [list(semantic) for semantic in orbit] for orbit in local_orbits
    ],
    "candidate_multiplicities": [
      len(groups[anchor]) for anchor in local_anchors
    ],
    "candidates_tested": local_tested,
    "solver_status_counts": {
      str(status): count
      for status, count in sorted(local_status_counts.items())
    },
    "feasible": local_feasible is not None,
    "exhaustive": local_feasible is None,
  }
  if local_feasible is not None:
    local_record["exact_integer_certificate"] = (
      system.exact_integer_certificate(
        local_feasible[0], local_feasible[1].x
      )
    )

  oracle_record = {
    "warning": (
      "Uses the independently solved catalog face as an oracle; this measures "
      "repair radius but is not a prime-uniform selector or generator."
    ),
    "base_catalog_overlap": sum(
      base[semantic] == catalog[semantic] for semantic in base
    ),
    "mismatched_fibers": len(mismatch),
    "mismatched_complement_orbits": len(mismatch_orbits),
    "orbits": [
      [list(semantic) for semantic in orbit] for orbit in mismatch_orbits
    ],
    "candidates_tested": oracle_tested,
    "solver_status_counts": {
      str(status): count
      for status, count in sorted(oracle_status_counts.items())
    },
    "exhaustively_infeasible_radii": completed_smaller_radii,
    "minimum_feasible_catalog_orbit_radius": (
      None if oracle_feasible is None else len(oracle_feasible[0])
    ),
  }
  if oracle_feasible is not None:
    chosen, candidate, solved = oracle_feasible
    final_kind, final_trade = recognized_trade(problem, candidate)
    oracle_record.update({
      "chosen_orbit_indices": list(chosen),
      "chosen_orbits": [
        [list(semantic) for semantic in mismatch_orbits[index]]
        for index in chosen
      ],
      "selected_codebook": [
        {
          "semantic": list(semantic),
          "row": list(candidate[semantic]),
        }
        for semantic in sorted(candidate)
      ],
      "recognized_trade_after_patch": _trade_payload(
        problem, final_kind, final_trade
      ),
      "exact_integer_certificate": system.exact_integer_certificate(
        candidate, solved.x
      ),
    })

  return {
    "analysis": "contextual complement-orbit patch-radius audit",
    "modulus": modulus,
    "target": 1,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "variable_count": problem.n,
    "base_left_policy": left_policy,
    "base_right_policy": right_policy,
    "first_recognized_trade": _trade_payload(problem, trade_kind, trade),
    "local_trade_fiber_exhaustion": local_record,
    "catalog_oracle_radius": oracle_record,
    "scope": (
      "Exact for the enumerated p-specific codebooks. It neither proves that "
      "the trade recognizers are complete nor constructs a uniform selector."
    ),
    "seconds": round(time.monotonic() - started, 3),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument(
    "--left-policy", default="complement_reverse_lexicographic"
  )
  parser.add_argument(
    "--right-policy", default="complement_reverse_lexicographic"
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  result = analyze(
    args.modulus,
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
    "local_feasible": result["local_trade_fiber_exhaustion"]["feasible"],
    "minimum_catalog_orbit_radius": result["catalog_oracle_radius"]
      ["minimum_feasible_catalog_orbit_radius"],
    "seconds": result["seconds"],
    "output": str(args.output),
  }))


if __name__ == "__main__":
  main()
