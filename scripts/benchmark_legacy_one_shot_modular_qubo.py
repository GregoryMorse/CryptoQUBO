#!/usr/bin/env python3
"""Benchmark the legacy one-shot grouped ideal-QUBO MILP on one radix pair."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.factoring_qubo import get_qubo_unenc_solve, shuffle_coeffs
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  qubo_energy,
)


def parse_basis(value: str) -> tuple[int, ...]:
  basis = tuple(int(part) for part in value.split(",") if part)
  if not basis:
    raise argparse.ArgumentTypeError("basis must not be empty")
  return basis


def verify(problem, coefficients):
  groups = problem.semantic_groups()
  valid_rows = {row for rows in groups.values() for row in rows}
  minimum_invalid = None
  for row in itertools.product((0, 1), repeat=problem.n):
    energy = qubo_energy(coefficients, row, ())
    if row in valid_rows:
      if energy < 0:
        return False, f"negative valid energy at {row}"
    else:
      minimum_invalid = energy if minimum_invalid is None else min(
        minimum_invalid, energy
      )
      if energy < 1:
        return False, f"invalid energy below one at {row}"
  for semantic, rows in groups.items():
    if not any(qubo_energy(coefficients, row, ()) == 0 for row in rows):
      return False, f"no zero representative for {semantic}"
  return True, f"minimum invalid energy {minimum_invalid}"


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--left-basis", type=parse_basis, required=True)
  parser.add_argument("--right-basis", type=parse_basis, required=True)
  parser.add_argument("--coefficient-bound", type=int)
  parser.add_argument("--timeout", type=float, default=120.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  problem = ExistentialModularMultiplicationProblem(
    args.modulus, args.target, args.left_basis, args.right_basis
  )
  groups = problem.semantic_groups()
  group_ids = {semantic: index for index, semantic in enumerate(sorted(groups))}
  mintermgroups = {
    row: group_ids[semantic]
    for semantic, rows in groups.items()
    for row in rows
  }

  def relation(*row):
    split = len(problem.left_basis)
    left = sum(bit * weight for bit, weight in zip(
      row[:split], problem.left_basis
    )) % problem.modulus
    right = sum(bit * weight for bit, weight in zip(
      row[split:], problem.right_basis
    )) % problem.modulus
    return None if left * right % problem.modulus == problem.target else False

  started = time.monotonic()
  result = get_qubo_unenc_solve(
    relation, problem.n, 0, nomin=True, mtermgroups=mintermgroups,
    coefficient_bound=args.coefficient_bound,
    timeout=args.timeout, threads=args.threads,
  )
  elapsed = time.monotonic() - started
  coefficients = ()
  verified = False
  verification = "no incumbent"
  if result is not None:
    coefficients = tuple(shuffle_coeffs(result[0], problem.n, 0))
    verified, verification = verify(problem, coefficients)
    if not verified:
      raise AssertionError(verification)
  payload = {
    "method": "legacy-get-qubo-unenc-one-shot",
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "coefficient_bound": args.coefficient_bound,
    "elapsed_seconds": elapsed,
    "status": "sat" if coefficients else "not_found_or_timeout",
    "coefficients": list(coefficients),
    "max_abs_coefficient": max(map(abs, coefficients), default=None),
    "verified": verified,
    "verification": verification,
    "semantic_fibers": len(groups),
    "valid_rows": len(mintermgroups),
  }
  serialized = json.dumps(payload, indent=2) + "\n"
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(serialized, encoding="utf-8")
  print(serialized, end="")


if __name__ == "__main__":
  main()
