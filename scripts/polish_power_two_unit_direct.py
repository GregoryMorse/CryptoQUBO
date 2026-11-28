#!/usr/bin/env python3
"""Integer-polish a solver-free power-of-two unit-product codebook."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  direct_power_of_two_unit_product_qubo,
  synthesize_existential_modular_multiplication_qubo,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("exponent", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--coefficient-bound", type=int, default=2)
  parser.add_argument("--timeout", type=float, default=21_600)
  parser.add_argument("--threads", type=int, default=16)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=40)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  problem, direct = direct_power_of_two_unit_product_qubo(
    args.exponent, args.target
  )
  if not direct.zero_witnesses:
    parser.error("the direct constructor did not retain a finite codebook")
  codebook = {
    semantic: original
    for semantic, original, auxiliary in direct.zero_witnesses
    if not auxiliary
  }
  if len(codebook) != len(direct.zero_witnesses):
    parser.error("the selected direct construction uses auxiliary bits")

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
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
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
    "modulus", "target", "status", "quality"
  )}))


if __name__ == "__main__":
  main()
