#!/usr/bin/env python3
"""Search only auxiliary colors for a transferred modular codebook."""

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
  qubo_energy,
  synthesize_normalized_existential_modular_multiplication_qubo,
)


def parse_basis(text: str) -> tuple[int, ...]:
  basis = tuple(int(value) for value in text.split(",") if value)
  if not basis:
    raise argparse.ArgumentTypeError("basis cannot be empty")
  return basis


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--left-basis", type=parse_basis, required=True)
  parser.add_argument("--right-basis", type=parse_basis)
  parser.add_argument("--source-modulus", type=int, default=67)
  parser.add_argument("--source-target", type=int, default=1)
  parser.add_argument("--choice-rank", type=int, default=0)
  parser.add_argument("--auxiliary-bits", type=int, default=1)
  parser.add_argument("--timeout", type=float, default=1800.0)
  parser.add_argument("--recovery-timeout", type=float, default=180.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=8.0)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--initial-global-rows", type=int, default=4096)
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
  if source is None:
    raise ValueError("source catalog entry is missing")
  if int(source[0]) + int(source[1]) != problem.n or source[7]:
    raise ValueError(
      "source and target need equal original width and zero auxiliaries"
    )
  source_coefficients = tuple(source[6])
  codebook = {}
  for semantic, rows in problem.semantic_groups().items():
    ranked = sorted(rows, key=lambda row: (
      qubo_energy(source_coefficients, row, ()),
      sum(row),
      row,
    ))
    codebook[semantic] = ranked[
      min(args.choice_rank, len(ranked) - 1)
    ]

  result = synthesize_normalized_existential_modular_multiplication_qubo(
    problem,
    args.auxiliary_bits,
    timeout=args.timeout,
    recovery_timeout=args.recovery_timeout,
    threads=args.threads,
    soft_memory_limit_gb=args.soft_memory_limit_gb,
    seed=args.seed,
    selector_formulation="indicator",
    initial_global_rows=args.initial_global_rows,
    fixed_codebook=codebook,
  )
  payload = {
    "search": "fixed-transferred-codebook-auxiliary-colors",
    "source_modulus": args.source_modulus,
    "source_target": args.source_target,
    "choice_rank": args.choice_rank,
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "original_bits": problem.n,
    "auxiliary_bits": result.nsubs,
    "status": result.status,
    "message": result.message,
    "seed": args.seed,
    "coefficients": list(result.coefficients),
    "zero_witnesses": list(result.zero_witnesses),
    "candidate_zero_witnesses": list(
      result.candidate_zero_witnesses
    ),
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
