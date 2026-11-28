#!/usr/bin/env python3
"""Test the exact 21-variable compressed inverse codebook modulo 512.

The four majority corrections in the standard inverse polynomial have
weights 256, 384, 448, and 256.  Since two equal weight-256 coordinates add
modulo 512 as their XOR, the exact radix codebook needs only three correction
coordinates.  This script fixes that 12+9-variable codebook and searches for
an integer quadratic separator; it does not enumerate unrelated radices.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  synthesize_existential_modular_multiplication_qubo,
)


def majority(bits: tuple[int, ...], indices: tuple[int, int, int]) -> int:
  return int(sum(bits[index] for index in indices) >= 2)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--coefficient-bound", type=int, default=2)
  parser.add_argument("--timeout", type=float, default=21_600)
  parser.add_argument("--threads", type=int, default=32)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=96)
  parser.add_argument("--seed", type=int, default=51221)
  parser.add_argument("--output", type=Path, required=True)
  parser.add_argument(
    "--verify-only",
    action="store_true",
    help="verify and emit the exact compressed codebook without solving",
  )
  args = parser.parse_args()

  modulus = 512
  target = args.target % modulus
  if target % 2 != 1:
    parser.error("target must be odd modulo 512")

  # Constant and singleton inverse coefficients, followed by the XOR-merged
  # weight-256 correction and the remaining weight-384/448 majorities.
  left_basis = (
    1, 170, 204, 56, 240, 480, 448, 384, 256,
    256, 384, 448,
  )
  right_basis = tuple(
    target * weight % modulus
    for weight in (1, 2, 4, 8, 16, 32, 64, 128, 256)
  )
  problem = ExistentialModularMultiplicationProblem(
    modulus, target, left_basis, right_basis
  )

  codebook: dict[tuple[int, int], tuple[int, ...]] = {}
  for mask in range(1 << 8):
    free = tuple((mask >> bit) & 1 for bit in range(8))
    first = majority(free, (0, 1, 4))
    second = majority(free, (0, 1, 3))
    third = majority(free, (0, 1, 2))
    fourth = majority(free, (0, 2, 3))
    original = (
      (1, *free, first ^ fourth, second, third)
      + (1, *free)
    )
    semantic = problem.residues(original)
    if semantic[0] * semantic[1] % modulus != target:
      raise AssertionError("compressed correction codebook is not inverse")
    if semantic in codebook:
      raise AssertionError("compressed codebook duplicated a semantic pair")
    codebook[semantic] = original
  expected = {
    (value, target * pow(value, -1, modulus) % modulus)
    for value in range(1, modulus, 2)
  }
  if set(codebook) != expected:
    raise AssertionError("compressed codebook misses a unit inverse pair")
  feature_matrix = np.asarray([
    (
      *original,
      *(
        original[first] * original[second]
        for first, second in itertools.combinations(range(problem.n), 2)
      ),
      1,
    )
    for original in codebook.values()
  ], dtype=float)
  feature_rank = int(np.linalg.matrix_rank(feature_matrix))
  feature_count = int(feature_matrix.shape[1])

  if args.verify_only:
    payload = {
      "modulus": modulus,
      "target": target,
      "left_basis": list(left_basis),
      "right_basis": list(right_basis),
      "variables": problem.n,
      "semantic_pairs": len(codebook),
      "quadratic_feature_count": feature_count,
      "valid_feature_rank": feature_rank,
      "valid_nullity": feature_count - feature_rank,
      "status": "codebook-verified",
    }
    rendered = json.dumps(payload, indent=2) + "\n"
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
    print(rendered, end="")
    return

  polished = synthesize_existential_modular_multiplication_qubo(
    problem,
    0,
    coefficient_bound=args.coefficient_bound,
    timeout=args.timeout,
    fixed_codebook=codebook,
    threads=args.threads,
    soft_memory_limit_gb=args.soft_memory_limit_gb,
    seed=args.seed,
    integer_coefficients=True,
  )
  coefficients = tuple(int(value) for value in polished.coefficients)
  payload = {
    "modulus": modulus,
    "target": target,
    "left_basis": list(left_basis),
    "right_basis": list(right_basis),
    "variables": problem.n,
    "auxiliary_bits": polished.nsubs,
    "status": polished.status,
    "message": polished.message,
    "coefficient_bound": args.coefficient_bound,
    "coefficients": list(coefficients),
    "quality": (
      {
        "max_abs": max(map(abs, coefficients)),
        "nnz": sum(value != 0 for value in coefficients),
        "l1": sum(map(abs, coefficients)),
      }
      if coefficients else None
    ),
    "zero_witnesses": [
      [list(semantic), list(original), list(auxiliary)]
      for semantic, original, auxiliary in polished.zero_witnesses
    ],
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "modulus", "target", "variables", "status", "quality"
  )}))


if __name__ == "__main__":
  main()
