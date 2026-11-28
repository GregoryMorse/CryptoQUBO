#!/usr/bin/env python3
"""Exhaustively verify an exact dyadic QUBO elimination chain."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

def _bits(word: int, width: int) -> tuple[int, ...]:
  return tuple((word >> (width - 1 - index)) & 1 for index in range(width))


def _evaluate(coefficients: tuple[int, ...], bits: tuple[int, ...]) -> int:
  """Evaluate historical linear/pair/constant modular-cache ordering."""
  width = len(bits)
  result = coefficients[-1] + sum(
    coefficients[index] * bit for index, bit in enumerate(bits)
  )
  position = width
  for first in range(width):
    for second in range(first + 1, width):
      result += coefficients[position] * bits[first] * bits[second]
      position += 1
  return result


def _recover(values: dict[str, int], stack: list[dict]) -> tuple[dict[str, int], int]:
  result = dict(values)
  ties = 0
  for record in reversed(stack):
    local = int(record["local_constant"]) + sum(
      int(weight) * result[name]
      for name, weight in record["local_weights"].items()
    )
    if local < 0:
      result[record["variable"]] = 1
    else:
      result[record["variable"]] = 0
      ties += int(local == 0)
  return result, ties


def verify(catalog: Path, chain: Path, modulus: int) -> dict:
  source = json.loads(catalog.read_text(encoding="utf-8"))
  entry = next(record for record in source["entries"]
               if int(record["modulus"]) == modulus)
  reduced = json.loads(chain.read_text(encoding="utf-8"))
  left_width = len(entry["left_basis"])
  right_width = len(entry["right_basis"])
  original_names = tuple([f"L{index}" for index in range(left_width)]
                         + [f"R{index}" for index in range(right_width)])
  remaining = tuple(reduced["variables"])
  reduced_coefficients = tuple(map(int, reduced["coefficients"]))
  original_coefficients = tuple(map(int, entry["coefficients"]))
  minimum = None
  zero_count = 0
  maximum_ties = 0
  canonical_semantics = set()
  for word in range(1 << len(remaining)):
    row = _bits(word, len(remaining))
    reduced_energy = _evaluate(reduced_coefficients, row)
    values, ties = _recover(dict(zip(remaining, row)), reduced["recovery_stack"])
    original_row = tuple(values[name] for name in original_names)
    original_energy = _evaluate(original_coefficients, original_row)
    if original_energy != reduced_energy:
      raise AssertionError(
        f"energy mismatch at reduced word {word}: {reduced_energy} != {original_energy}"
      )
    minimum = reduced_energy if minimum is None else min(minimum, reduced_energy)
    maximum_ties = max(maximum_ties, ties)
    if reduced_energy != 0:
      continue
    zero_count += 1
    left = (int(entry["left_offset"]) + sum(
      int(weight) * original_row[index]
      for index, weight in enumerate(entry["left_basis"])
    )) % modulus
    right = (int(entry["right_offset"]) + sum(
      int(weight) * original_row[left_width + index]
      for index, weight in enumerate(entry["right_basis"])
    )) % modulus
    if left * right % modulus != int(entry["target"]):
      raise AssertionError(f"recovered zero is invalid: {(left, right)}")
    canonical_semantics.add((left, right))
  if minimum != 0:
    raise AssertionError(f"reduced QUBO minimum is {minimum}, expected zero")

  projected_witnesses = {}
  for semantic, bits, _auxiliary in entry["zero_witnesses"]:
    values = dict(zip(original_names, map(int, bits)))
    projected = tuple(values[name] for name in remaining)
    if _evaluate(reduced_coefficients, projected) != 0:
      raise AssertionError(f"catalog witness {semantic} does not project to zero")
    projected_witnesses.setdefault(projected, []).append(tuple(map(int, semantic)))
  covered = {semantic for group in projected_witnesses.values() for semantic in group}
  expected = 1 << (modulus.bit_length() - 2)
  if len(covered) != expected:
    raise AssertionError(f"only {len(covered)} of {expected} inverse semantics covered")
  return {
    "format": "cryptoqubo.dyadic-exact-elimination-audit.v1",
    "verified": True,
    "modulus": modulus,
    "remaining_variables": len(remaining),
    "eliminated_variables": len(reduced["recovery_stack"]),
    "exhaustive_reduced_rows": 1 << len(remaining),
    "minimum_energy": minimum,
    "zero_count": zero_count,
    "canonical_recovery_semantics": len(canonical_semantics),
    "covered_catalog_semantics": len(covered),
    "distinct_projected_catalog_witnesses": len(projected_witnesses),
    "maximum_projection_collision": max(map(len, projected_witnesses.values())),
    "maximum_canonical_ties": maximum_ties,
    "maximum_absolute_coefficient": max(map(abs, reduced_coefficients)),
    "nnz": sum(value != 0 for value in reduced_coefficients),
    "interpretation": reduced["interpretation"],
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--catalog", type=Path,
                      default=Path("sat_qubo/data/qubo_mod_n_eq_k_affine_dyadic_maxQ2.json"))
  parser.add_argument("--chain", type=Path, required=True)
  parser.add_argument("--modulus", type=int, default=1024)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = verify(args.catalog, args.chain, args.modulus)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps(payload))


if __name__ == "__main__":
  main()
