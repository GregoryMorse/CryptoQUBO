#!/usr/bin/env python3
"""Run the exact aux=0 direct ILP from a same-width catalog warm start."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  canonical_modular_target,
  qubo_energy,
  synthesize_existential_modular_multiplication_qubo,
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
  parser.add_argument("--source-modulus", type=int, required=True)
  parser.add_argument("--source-target", type=int, default=1)
  parser.add_argument("--choice-rank", type=int, default=0)
  parser.add_argument("--coefficient-bound", type=int, default=1024)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=16.0)
  parser.add_argument(
    "--selector-formulation",
    choices=("indicator", "big-m"),
    default="indicator",
  )
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  right_basis = args.right_basis or args.left_basis
  problem = ExistentialModularMultiplicationProblem(
    args.modulus, args.target, args.left_basis, right_basis
  )
  source = load_modular_cache().get(
    (
      args.source_modulus,
      args.source_target % args.source_modulus,
      False,
    )
  )
  if source is None or source[7]:
    raise ValueError("a zero-auxiliary source catalog entry is required")
  if int(source[0]) + int(source[1]) != problem.n:
    raise ValueError("source and target original widths must agree")
  source_coefficients = tuple(source[6])
  initial_witnesses = []
  for semantic, rows in sorted(problem.semantic_groups().items()):
    ranked = sorted(rows, key=lambda row: (
      qubo_energy(source_coefficients, row, ()),
      sum(row),
      row,
    ))
    original = ranked[min(args.choice_rank, len(ranked) - 1)]
    initial_witnesses.append((semantic, original, ()))

  result = synthesize_existential_modular_multiplication_qubo(
    problem,
    0,
    coefficient_bound=args.coefficient_bound,
    timeout=args.timeout,
    threads=args.threads,
    soft_memory_limit_gb=args.soft_memory_limit_gb,
    selector_formulation=args.selector_formulation,
    seed=args.seed,
    initial_coefficients=source_coefficients,
    initial_zero_witnesses=initial_witnesses,
  )
  gcd_class, unit_lift = canonical_modular_target(
    problem.modulus, problem.target
  )
  payload = {
    "search": "direct-zero-auxiliary-catalog-warm-start",
    "source_modulus": args.source_modulus,
    "source_target": args.source_target,
    "choice_rank": args.choice_rank,
    "modulus": problem.modulus,
    "target": problem.target,
    "gcd_class": gcd_class,
    "unit_lift": unit_lift,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "original_bits": problem.n,
    "auxiliary_bits": 0,
    "status": result.status,
    "message": result.message,
    "seed": args.seed,
    "selector_formulation": args.selector_formulation,
    "coefficients": list(result.coefficients),
    "zero_witnesses": list(result.zero_witnesses),
  }
  serialized = json.dumps(payload, indent=2) + "\n"
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(serialized, encoding="utf-8")
    print(json.dumps({
      "status": result.status,
      "coefficient_count": len(result.coefficients),
      "output": str(args.output),
    }))
  else:
    print(serialized, end="")


if __name__ == "__main__":
  main()
