#!/usr/bin/env python3
"""Expand and exactly verify swap-orbit coefficients in CEGAR checkpoints."""

from __future__ import annotations

import argparse
from collections import defaultdict
import itertools
import json
from pathlib import Path
import sys
from typing import Sequence

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  qubo_energy,
)
from scripts.search_modular_codebook_cegar import operand_swap_permutation


def swap_feature_orbits(
    problem: ExistentialModularMultiplicationProblem,
    auxiliary_bits: int = 0,
) -> tuple[tuple[int, ...], ...]:
  """Reproduce ``CodebookCegar``'s ordinary-feature swap orbits."""
  n = problem.n
  total = n + auxiliary_bits
  terms = (
    *((index,) for index in range(n)),
    *((first, second) for first in range(n) for second in range(first + 1, n)),
    *((original, n + auxiliary)
      for auxiliary in range(auxiliary_bits) for original in range(n)),
    *((n + auxiliary,) for auxiliary in range(auxiliary_bits)),
    *((n + first, n + second)
      for first in range(auxiliary_bits)
      for second in range(first + 1, auxiliary_bits)),
    (),
  )
  permutation = operand_swap_permutation(problem, auxiliary_bits)
  if len(permutation) != total:
    raise AssertionError("invalid operand permutation")
  term_index = {term: index for index, term in enumerate(terms)}
  parent = list(range(len(terms)))

  def find(index: int) -> int:
    while parent[index] != index:
      parent[index] = parent[parent[index]]
      index = parent[index]
    return index

  def union(first: int, second: int) -> None:
    first, second = find(first), find(second)
    if first != second:
      parent[second] = first

  for index, term in enumerate(terms):
    transformed = tuple(sorted(permutation[coordinate] for coordinate in term))
    union(index, term_index[transformed])
  members: dict[int, list[int]] = defaultdict(list)
  for index in range(len(terms)):
    members[find(index)].append(index)
  return tuple(tuple(orbit) for _root, orbit in sorted(members.items()))


def expand_swap_orbit_coefficients(
    problem: ExistentialModularMultiplicationProblem,
    reduced: Sequence[int | float],
    auxiliary_bits: int = 0,
) -> tuple[int | float, ...]:
  orbits = swap_feature_orbits(problem, auxiliary_bits)
  if len(reduced) != len(orbits):
    raise ValueError(
      f"expected {len(orbits)} swap-orbit coefficients, got {len(reduced)}"
    )
  full_count = max(itertools.chain.from_iterable(orbits)) + 1
  expanded: list[int | float] = [0] * full_count
  for value, orbit in zip(reduced, orbits):
    for index in orbit:
      expanded[index] = value
  return tuple(expanded)


def normalize(path: Path, *, write: bool) -> dict:
  payload = json.loads(path.read_text(encoding="utf-8"))
  if not payload.get("operand_swap_symmetry"):
    raise ValueError(f"{path} is not marked operand-symmetric")
  auxiliary_bits = int(payload.get("auxiliary_bits", 0))
  if auxiliary_bits:
    raise ValueError("streaming normalizer currently supports zero auxiliaries")
  problem = ExistentialModularMultiplicationProblem(
    int(payload["modulus"]), int(payload["target"]),
    tuple(map(int, payload["left_basis"])),
    tuple(map(int, payload["right_basis"])),
  )
  full_count = problem.n * (problem.n + 1) // 2 + 1
  coefficients = tuple(payload.get("coefficients", ()))
  stored_reduced = tuple(payload.get("symmetry_reduced_coefficients", ()))
  if stored_reduced:
    reduced = stored_reduced
    expanded = expand_swap_orbit_coefficients(problem, reduced)
    if len(coefficients) == full_count and coefficients != expanded:
      raise ValueError("stored ordinary and orbit-reduced coefficients disagree")
  elif len(coefficients) != full_count:
    reduced = coefficients
    expanded = expand_swap_orbit_coefficients(problem, reduced)
  else:
    raise ValueError("ordinary coefficients lack orbit-reduced metadata")

  if any(value != int(value) for value in expanded):
    raise ValueError("checkpoint coefficients are not exact integers")
  expanded = tuple(map(int, expanded))
  closure = set()
  for original in itertools.product((0, 1), repeat=problem.n):
    energy = qubo_energy(expanded, original)
    minimum = 0 if problem.is_valid(original) else 1
    if energy < minimum:
      raise ValueError(
        f"global separation violation at {original}: {energy} < {minimum}"
      )
    if energy == 0:
      closure.add(problem.residues(original))

  groups = problem.semantic_groups()
  active_pairs = payload.get("active_pairs")
  if active_pairs is not None:
    active = {tuple(map(int, pair)) for pair in active_pairs}
  elif payload.get("active_lefts") is not None:
    lefts = set(map(int, payload["active_lefts"]))
    active = {semantic for semantic in groups if semantic[0] in lefts}
  else:
    active = set(groups)
  missing = active - closure
  if missing:
    raise ValueError(f"active semantic fibers lack zeros: {sorted(missing)}")
  expected_closure = {
    tuple(map(int, semantic)) for semantic in payload.get("closure_semantics", ())
  }
  if expected_closure and expected_closure != closure:
    raise ValueError("recomputed closure differs from checkpoint closure")

  payload["symmetry_reduced_coefficients"] = list(map(int, reduced))
  payload["coefficients"] = list(expanded)
  payload["coefficient_layout"] = "ordinary_qubo"
  payload["closure_size"] = len(closure)
  payload["closure_semantics"] = [list(semantic) for semantic in sorted(closure)]
  if write:
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)
  return {
    "path": path.as_posix(),
    "reduced_coefficients": len(reduced),
    "ordinary_coefficients": len(expanded),
    "closure_size": len(closure),
    "maximum_absolute_coefficient": max(map(abs, expanded), default=0),
    "written": write,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("checkpoints", nargs="+", type=Path)
  parser.add_argument("--write", action="store_true")
  args = parser.parse_args()
  for path in args.checkpoints:
    print(json.dumps(normalize(path, write=args.write)), flush=True)


if __name__ == "__main__":
  main()
