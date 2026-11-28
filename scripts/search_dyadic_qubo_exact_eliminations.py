#!/usr/bin/env python3
"""Search exact quadratic variable-elimination chains in a dyadic QUBO.

Eliminating Boolean ``z`` from ``Q(x,z)=A(x)+z L(x)`` replaces its terms by
``min(0,L(x))``.  When the unique multilinear expansion of that negative-part
function has degree at most two, the projected energy is again an exact QUBO.
The eliminated bit is recovered in reverse order from the sign of ``L``;
when ``L=0`` either value is an energy-preserving lift.

This is a direct-solver reduction, not an affine-radix leaf transformation.
It preserves the exact minimum energy and the projection of the zero set.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))


def _unpack(values: tuple[int, ...], names: tuple[str, ...]):
  width = len(names)
  expected = 1 + width + width * (width - 1) // 2
  if len(values) != expected:
    raise ValueError(f"expected {expected} coefficients, got {len(values)}")
  # The affine-dyadic cache follows the historical modular-QUBO order:
  # linear terms, then lexicographic pairs, then the constant.
  terms = {(): values[-1]}
  for index, name in enumerate(names):
    terms[(name,)] = values[index]
  position = width
  for first in range(width):
    for second in range(first + 1, width):
      terms[tuple(sorted((names[first], names[second])))] = values[position]
      position += 1
  return {term: value for term, value in terms.items() if value}


def _pack(terms: dict[tuple[str, ...], int], names: tuple[str, ...]):
  result = [terms.get((name,), 0) for name in names]
  result.extend(terms.get(tuple(sorted((names[first], names[second]))), 0)
                for first in range(len(names))
                for second in range(first + 1, len(names)))
  result.append(terms.get((), 0))
  return tuple(result)


def _mobius(values: list[int]) -> list[int]:
  result = list(values)
  width = (len(values) - 1).bit_length()
  for bit in range(width):
    mask = 1 << bit
    for word in range(len(result)):
      if word & mask:
        result[word] -= result[word ^ mask]
  return result


def eliminate(terms: dict[tuple[str, ...], int], names: tuple[str, ...], name: str):
  local_constant = terms.get((name,), 0)
  neighbors = []
  for other in names:
    if other == name:
      continue
    value = terms.get(tuple(sorted((name, other))), 0)
    if value:
      neighbors.append((other, value))
  values = [
    min(0, local_constant + sum(
      value * ((word >> position) & 1)
      for position, (_other, value) in enumerate(neighbors)
    ))
    for word in range(1 << len(neighbors))
  ]
  expansion = _mobius(values)
  degree = max((word.bit_count() for word, value in enumerate(expansion) if value),
               default=0)
  if degree > 2:
    return None
  updated = defaultdict(int)
  for term, value in terms.items():
    if name not in term:
      updated[term] += value
  for word, value in enumerate(expansion):
    if not value:
      continue
    term = tuple(sorted(neighbors[position][0]
                        for position in range(len(neighbors))
                        if word & (1 << position)))
    updated[term] += value
  updated = {term: value for term, value in updated.items() if value}
  remaining = tuple(item for item in names if item != name)
  return updated, remaining, {
    "variable": name,
    "local_constant": local_constant,
    "local_weights": {other: value for other, value in neighbors},
    "local_degree": len(neighbors),
    "negative_part_degree": degree,
  }


def _key(terms, names):
  return names, _pack(terms, names)


def search(catalog: Path, modulus: int, beam_width: int, maximum_depth: int):
  catalog_payload = json.loads(catalog.read_text(encoding="utf-8"))
  entry = next(record for record in catalog_payload["entries"]
               if int(record["modulus"]) == modulus)
  left_width = len(entry["left_basis"])
  right_width = len(entry["right_basis"])
  names = tuple([f"L{index}" for index in range(left_width)]
                + [f"R{index}" for index in range(right_width)])
  coefficients = tuple(map(int, entry["coefficients"]))
  initial_terms = _unpack(coefficients, names)
  frontier = [(initial_terms, names, [])]
  best = frontier[0]
  levels = []
  for depth in range(1, maximum_depth + 1):
    candidates = {}
    attempts = 0
    for terms, current_names, history in frontier:
      for name in current_names:
        attempts += 1
        result = eliminate(terms, current_names, name)
        if result is None:
          continue
        updated, remaining, record = result
        record["remaining_variables"] = len(remaining)
        record["maximum_absolute_coefficient"] = max(
          map(abs, _pack(updated, remaining)), default=0,
        )
        record["nnz"] = len(updated)
        state = (updated, remaining, [*history, record])
        key = _key(updated, remaining)
        incumbent = candidates.get(key)
        if incumbent is None or tuple(item["variable"] for item in state[2]) < tuple(
            item["variable"] for item in incumbent[2]):
          candidates[key] = state
    ranked = sorted(candidates.values(), key=lambda item: (
      max(map(abs, _pack(item[0], item[1])), default=0),
      len(item[0]),
      tuple(record["local_degree"] for record in item[2]),
      tuple(record["variable"] for record in item[2]),
    ))
    levels.append({
      "depth": depth,
      "attempts": attempts,
      "exact_quadratic_candidates": len(candidates),
      "retained": min(len(ranked), beam_width),
      "best_maximum_absolute_coefficient": (
        max(map(abs, _pack(ranked[0][0], ranked[0][1]))) if ranked else None
      ),
      "best_nnz": len(ranked[0][0]) if ranked else None,
    })
    if not ranked:
      break
    frontier = ranked[:beam_width]
    best = frontier[0]
  terms, remaining, history = best
  packed = _pack(terms, remaining)
  digest = hashlib.sha256(json.dumps({
    "variables": remaining, "coefficients": packed,
  }, sort_keys=True).encode()).hexdigest()
  return {
    "format": "cryptoqubo.dyadic-exact-elimination-chain.v1",
    "catalog": str(catalog),
    "modulus": modulus,
    "source_variables": len(names),
    "remaining_variables": len(remaining),
    "eliminated_variables": len(history),
    "variables": list(remaining),
    "coefficients": list(packed),
    "maximum_absolute_coefficient": max(map(abs, packed), default=0),
    "nnz": sum(value != 0 for value in packed),
    "recovery_stack": history,
    "levels": levels,
    "coefficient_sha256": digest,
    "exact_energy_projection": True,
    "interpretation": (
      "direct QUBO with reverse local-field recovery; not a composable affine-radix leaf"
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--catalog", type=Path,
                      default=Path("sat_qubo/data/qubo_mod_n_eq_k_affine_dyadic_maxQ2.json"))
  parser.add_argument("--modulus", type=int, default=1024)
  parser.add_argument("--beam-width", type=int, default=1000)
  parser.add_argument("--maximum-depth", type=int, default=12)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(args.catalog, args.modulus, args.beam_width, args.maximum_depth)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "remaining_variables", "eliminated_variables",
    "maximum_absolute_coefficient", "nnz",
  )}))


if __name__ == "__main__":
  main()
