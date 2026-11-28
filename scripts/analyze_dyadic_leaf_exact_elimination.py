#!/usr/bin/env python3
"""Test exact one-coordinate eliminations of a cached affine-dyadic QUBO.

For a QUBO ``Q(x,z)=A(x)+z L(x)``, eliminating ``z`` gives the exact
projected energy ``A(x)+min(0,L(x))``.  This script computes the multilinear
expansion of the latter local function.  Whenever it is quadratic, it emits
the exact 23-variable projected QUBO and tests whether the surviving left
coordinates still admit an affine inverse decoder modulo ``2**r``.

The test is solver-free and exact.  A negative result rules out literal
energy elimination only; it does not rule out a different ideal QUBO for the
same projected zero set.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system  # noqa: E402


def _unpack(coefficients: tuple[int, ...], width: int):
  expected = 1 + width + width * (width - 1) // 2
  if len(coefficients) != expected:
    raise ValueError(f"expected {expected} coefficients, got {len(coefficients)}")
  linear = list(coefficients[:width])
  pairs = {}
  position = width
  for first in range(width):
    for second in range(first + 1, width):
      pairs[first, second] = coefficients[position]
      position += 1
  return coefficients[-1], linear, pairs


def _mobius(values: list[int]) -> list[int]:
  result = list(values)
  width = (len(values) - 1).bit_length()
  for bit in range(width):
    mask = 1 << bit
    for word in range(len(values)):
      if word & mask:
        result[word] -= result[word ^ mask]
  return result


def _project_one(coefficients: tuple[int, ...], width: int, removed: int):
  constant, linear, pairs = _unpack(coefficients, width)
  survivors = tuple(index for index in range(width) if index != removed)
  neighbor_weights = []
  for index in survivors:
    key = (index, removed) if index < removed else (removed, index)
    if pairs[key]:
      neighbor_weights.append((index, pairs[key]))
  values = []
  for word in range(1 << len(neighbor_weights)):
    local = linear[removed] + sum(
      weight * ((word >> position) & 1)
      for position, (_index, weight) in enumerate(neighbor_weights)
    )
    values.append(min(0, local))
  expansion = _mobius(values)
  degree = max((word.bit_count() for word, value in enumerate(expansion) if value),
               default=0)
  result = {
    "removed": removed,
    "removed_degree": len(neighbor_weights),
    "neighbors": [index for index, _weight in neighbor_weights],
    "local_negative_part_degree": degree,
    "quadratic_projection": degree <= 2,
  }
  if degree > 2:
    return result

  new_linear = [linear[index] for index in survivors]
  new_pairs = {
    (first, second): pairs[tuple(sorted((survivors[first], survivors[second])))]
    for first in range(width - 1) for second in range(first + 1, width - 1)
  }
  new_constant = constant + expansion[0]
  survivor_position = {old: new for new, old in enumerate(survivors)}
  for word, value in enumerate(expansion):
    if not value or word == 0:
      continue
    active = [position for position in range(len(neighbor_weights)) if word & (1 << position)]
    if len(active) == 1:
      old = neighbor_weights[active[0]][0]
      new_linear[survivor_position[old]] += value
    elif len(active) == 2:
      old_a = neighbor_weights[active[0]][0]
      old_b = neighbor_weights[active[1]][0]
      key = tuple(sorted((survivor_position[old_a], survivor_position[old_b])))
      new_pairs[key] += value
    else:
      raise AssertionError("degree audit and reconstruction disagree")
  packed = [*new_linear]
  packed.extend(new_pairs[first, second]
                for first in range(width - 1)
                for second in range(first + 1, width - 1))
  packed.append(new_constant)
  result["coefficients"] = packed
  result["maximum_absolute_coefficient"] = max(map(abs, packed))
  result["nnz"] = sum(value != 0 for value in packed)
  return result


def _decoder_from_catalog_witnesses(entry: dict, removed: int):
  left_width = len(entry["left_basis"])
  if removed >= left_width:
    return None
  rows = []
  targets = []
  modulus = int(entry["modulus"])
  for semantic, bits, _auxiliary in entry["zero_witnesses"]:
    left = tuple(int(bit) for index, bit in enumerate(bits[:left_width])
                 if index != removed)
    rows.append((1, *left))
    targets.append(int(semantic[0]))
  solved = solve_power_of_two_modular_linear_system(
    tuple(rows), tuple(targets), modulus,
  )
  return None if solved is None else list(solved.particular)


def analyze(catalog: Path, modulus: int) -> dict:
  payload = json.loads(catalog.read_text(encoding="utf-8"))
  entry = next(record for record in payload["entries"]
               if int(record["modulus"]) == modulus)
  coefficients = tuple(map(int, entry["coefficients"]))
  width = int(entry["variables"])
  records = []
  for removed in range(width):
    record = _project_one(coefficients, width, removed)
    if record["quadratic_projection"]:
      record["witness_affine_decoder"] = _decoder_from_catalog_witnesses(
        entry, removed,
      )
    records.append(record)
  return {
    "format": "cryptoqubo.dyadic-exact-one-coordinate-elimination.v1",
    "catalog": str(catalog),
    "modulus": modulus,
    "source_variables": width,
    "projected_variables": width - 1,
    "quadratic_projection_count": sum(
      record["quadratic_projection"] for record in records
    ),
    "quadratic_affine_decoder_count": sum(
      record.get("witness_affine_decoder") is not None for record in records
    ),
    "records": records,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--catalog", type=Path,
                      default=Path("sat_qubo/data/qubo_mod_n_eq_k_affine_dyadic_maxQ2.json"))
  parser.add_argument("--modulus", type=int, default=1024)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = analyze(args.catalog, args.modulus)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "quadratic_projection_count", "quadratic_affine_decoder_count",
  )}))


if __name__ == "__main__":
  main()
