#!/usr/bin/env python3
"""One-shot bounded ideal-QUBO feasibility for one fixed radix pair."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  synthesize_existential_modular_multiplication_qubo,
)


def parse_basis(text: str) -> tuple[int, ...]:
  values = tuple(int(value) for value in text.split(",") if value)
  if not values:
    raise argparse.ArgumentTypeError("basis must contain at least one weight")
  return values


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--left-basis", type=parse_basis, required=True)
  parser.add_argument("--right-basis", type=parse_basis, required=True)
  parser.add_argument("--coefficient-bound", type=int, default=2)
  parser.add_argument("--timeout", type=float, default=75.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=20260812)
  parser.add_argument(
    "--selector-formulation", choices=("indicator", "big-m"),
    default="indicator",
  )
  parser.add_argument("--lp-prefilter", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  problem = ExistentialModularMultiplicationProblem(
    args.modulus, args.target, args.left_basis, args.right_basis,
  )
  started = time.monotonic()
  result = synthesize_existential_modular_multiplication_qubo(
    problem, 0, coefficient_bound=args.coefficient_bound,
    timeout=args.timeout, threads=args.threads, seed=args.seed,
    selector_formulation=args.selector_formulation,
    lp_prefilter=args.lp_prefilter,
    relaxation_timeout=min(args.timeout, 10.0) if args.lp_prefilter else None,
    soft_memory_limit_gb=4.0,
  )
  coefficients = list(map(int, result.coefficients)) if result.coefficients else None
  if coefficients is not None:
    status = "sat"
  elif result.status in {
      "unsat", "unsat_within_bound", "relaxation_unsat_within_bound"
  }:
    status = "unsat"
  else:
    status = "unknown"
  payload = {
    "method": "native-indicator-fixed-radix-bounded-ideal-qubo",
    "status": status,
    "solver_status": result.status,
    "modulus": args.modulus,
    "target": args.target,
    "left_basis": list(args.left_basis),
    "right_basis": list(args.right_basis),
    "variable_count": problem.n,
    "auxiliary_count": 0,
    "coefficient_bound": args.coefficient_bound,
    "selector_formulation": args.selector_formulation,
    "lp_prefilter": args.lp_prefilter,
    "max_abs_coefficient": (
      max(map(abs, coefficients)) if coefficients is not None else None
    ),
    "nonzero": (
      sum(value != 0 for value in coefficients)
      if coefficients is not None else None
    ),
    "l1": sum(map(abs, coefficients)) if coefficients is not None else None,
    "coefficients": coefficients,
    "verified": coefficients is not None,
    "elapsed_seconds": time.monotonic() - started,
    "solver_message": result.message,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
