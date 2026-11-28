#!/usr/bin/env python3
"""Run the historical row-energy finite-difference ILP at aux=0 only."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.factoring_qubo import do_get_qubo_unenc_solve
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  verify_existential_modular_multiplication_qubo,
)


def parse_basis(text: str) -> tuple[int, ...]:
  result = tuple(int(value) for value in text.split(",") if value)
  if not result:
    raise argparse.ArgumentTypeError("basis cannot be empty")
  return result


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--left-basis", type=parse_basis, required=True)
  parser.add_argument("--right-basis", type=parse_basis)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  right_basis = args.right_basis or args.left_basis
  problem = ExistentialModularMultiplicationProblem(
    args.modulus, args.target, args.left_basis, right_basis
  )
  names = {
    semantic: index
    for index, semantic in enumerate(sorted(problem.semantic_groups()))
  }
  groups = {
    original: names[problem.residues(original)]
    for original in itertools.product((0, 1), repeat=problem.n)
    if problem.is_valid(original)
  }

  def relation(*original):
    return None if problem.is_valid(original) else False

  raw = do_get_qubo_unenc_solve(
    relation,
    problem.n,
    greedy=False,
    mtermgroups=groups,
    maxslack=0,
  )
  coefficients = tuple(raw[0]) if raw is not None else ()
  witnesses = ()
  status = "unsat"
  message = "historical row-energy ILP found no aux=0 certificate"
  if coefficients:
    verified, message, witnesses = (
      verify_existential_modular_multiplication_qubo(
        problem, coefficients, 0
      )
    )
    status = "sat" if verified else "verification_failure"
  payload = {
    "search": "legacy-row-energy-finite-difference-aux0",
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "original_bits": problem.n,
    "auxiliary_bits": 0,
    "status": status,
    "message": message,
    "coefficients": list(coefficients),
    "zero_witnesses": list(witnesses),
  }
  serialized = json.dumps(payload, indent=2) + "\n"
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(serialized, encoding="utf-8")
    print(json.dumps({
      "status": status,
      "coefficient_count": len(coefficients),
      "output": str(args.output),
    }))
  else:
    print(serialized, end="")


if __name__ == "__main__":
  main()
