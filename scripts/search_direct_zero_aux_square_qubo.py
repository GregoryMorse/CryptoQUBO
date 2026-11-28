#!/usr/bin/env python3
"""Run the exact direct zero-auxiliary ILP for one modular-square radix pair."""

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
  ExistentialModularSquareProblem,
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
  parser.add_argument("--input-basis", type=parse_basis, required=True)
  parser.add_argument("--output-basis", type=parse_basis, required=True)
  parser.add_argument("--source-modulus", type=int, default=27)
  parser.add_argument("--coefficient-bound", type=int, default=1024)
  parser.add_argument("--timeout", type=float, default=30.0)
  parser.add_argument("--threads", type=int, default=2)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=4.0)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--continuous-coefficients", action="store_true")
  parser.add_argument(
    "--selector-formulation",
    choices=("indicator", "big-m", "mobius-energy"),
    default="indicator",
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  problem = ExistentialModularSquareProblem(
    args.modulus, args.input_basis, args.output_basis
  )
  source = load_modular_cache().get((args.source_modulus, -1, True))
  if source is None:
    raise ValueError("source square catalog entry is missing")
  if source[7] or int(source[0]) + len(source[4]) != problem.n:
    raise ValueError(
      "source must have equal original width and zero auxiliaries"
    )
  initial_coefficients = tuple(source[6])
  if max(map(abs, initial_coefficients), default=0) > args.coefficient_bound:
    raise ValueError("coefficient bound excludes the warm start")
  initial_witnesses = tuple(
    (
      semantic,
      min(
        rows,
        key=lambda row: (
          qubo_energy(initial_coefficients, row, ()),
          sum(row),
          row,
        ),
      ),
      (),
    )
    for semantic, rows in sorted(problem.semantic_groups().items())
  )
  result = synthesize_existential_modular_multiplication_qubo(
    problem,
    0,
    coefficient_bound=args.coefficient_bound,
    timeout=args.timeout,
    threads=args.threads,
    soft_memory_limit_gb=args.soft_memory_limit_gb,
    seed=args.seed,
    selector_formulation=args.selector_formulation,
    initial_coefficients=initial_coefficients,
    initial_zero_witnesses=initial_witnesses,
    integer_coefficients=not args.continuous_coefficients,
  )
  payload = {
    "relation": "square",
    "search": "direct-zero-auxiliary-square-ilp",
    "source_modulus": args.source_modulus,
    "coefficient_bound": args.coefficient_bound,
    "integer_coefficients": not args.continuous_coefficients,
    "selector_formulation": args.selector_formulation,
    "modulus": problem.modulus,
    "input_basis": list(problem.input_basis),
    "output_basis": list(problem.output_basis),
    "original_bits": problem.n,
    "auxiliary_bits": 0,
    "status": result.status,
    "message": result.message,
    "seed": args.seed,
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
