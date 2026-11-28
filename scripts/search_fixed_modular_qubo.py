#!/usr/bin/env python3
"""Search one disciplined fixed-modulus multiplication-codebook instance."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  canonical_modular_target,
  limited_residue_basis,
  synthesize_existential_modular_multiplication_qubo,
  synthesize_normalized_existential_modular_multiplication_qubo,
)


def _basis(text: str | None, modulus: int) -> tuple[int, ...]:
  if text is None:
    return limited_residue_basis(modulus)
  result = tuple(int(value) for value in text.split(",") if value)
  if not result:
    raise argparse.ArgumentTypeError("a basis cannot be empty")
  return result


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--auxiliary-bits", type=int, default=0)
  parser.add_argument("--left-basis")
  parser.add_argument("--right-basis")
  parser.add_argument("--coefficient-bound", type=int, default=64)
  parser.add_argument("--timeout", type=float)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument(
    "--recovery-timeout",
    type=float,
    default=60.0,
    help="seconds for each fixed-codebook coefficient recovery attempt",
  )
  parser.add_argument("--minimize-l1", action="store_true")
  parser.add_argument(
    "--normalized",
    action="store_true",
    help="use coefficient-bound-free normalized Gurobi synthesis",
  )
  parser.add_argument("--threads", type=int, default=2)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=2.0)
  parser.add_argument(
    "--selector-formulation",
    choices=("indicator", "big-m"),
    default="indicator",
    help=(
      "normalized Gurobi witness formulation; native indicators avoid the "
      "weak big-M root relaxation"
    ),
  )
  parser.add_argument(
    "--initial-global-rows",
    type=int,
    default=4096,
    help=(
      "initial invalid truth-table rows in normalized synthesis; zero loads "
      "the complete exact table before the first MIP solve"
    ),
  )
  parser.add_argument(
    "--max-left-representative-exceptions",
    type=int,
    help=(
      "share one raw left word across valid partners of each residue, "
      "allowing at most this many semantic exceptions"
    ),
  )
  parser.add_argument(
    "--auxiliary-color-by-left-valuation",
    action="store_true",
    help=(
      "restrict every prime-adic left-valuation layer to one auxiliary "
      "color (a discovery heuristic, not an impossibility proof)"
    ),
  )
  parser.add_argument(
    "--auxiliary-color-left-unit-depth",
    type=int,
    default=0,
    help=(
      "also key a valuation-shared auxiliary color by the left unit modulo "
      "p**DEPTH"
    ),
  )
  parser.add_argument(
    "--auxiliary-color-affine",
    action="store_true",
    help=(
      "restrict valuation/unit auxiliary colors to affine GF(2) functions"
    ),
  )
  parser.add_argument(
    "--fix-auxiliary-color-by-key",
    action="store_true",
    help=(
      "fix each sorted valuation/unit key to its binary auxiliary label"
    ),
  )
  parser.add_argument(
    "--fix-auxiliary-color-one-hot-valuation",
    action="store_true",
    help="fix each left valuation layer to a distinct one-hot auxiliary bit",
  )
  parser.add_argument(
    "--representative-policy",
    choices=(
      "lexicographic",
      "reverse_lexicographic",
      "minimum_hamming",
      "maximum_hamming",
    ),
  )
  parser.add_argument("--verbose", action="store_true")
  parser.add_argument("--output")
  args = parser.parse_args()

  left_basis = _basis(args.left_basis, args.modulus)
  right_basis = _basis(args.right_basis, args.modulus)
  problem = ExistentialModularMultiplicationProblem(
    args.modulus, args.target, left_basis, right_basis
  )
  gcd_class, unit_lift = canonical_modular_target(
    args.modulus, args.target
  )
  if args.normalized:
    if args.representative_policy:
      parser.error(
        "--representative-policy is not used by normalized synthesis"
      )
    result = synthesize_normalized_existential_modular_multiplication_qubo(
      problem,
      args.auxiliary_bits,
      timeout=args.timeout,
      verbose=args.verbose,
      seed=args.seed,
      threads=args.threads,
      soft_memory_limit_gb=args.soft_memory_limit_gb,
      fixed_max_left_exceptions=(
        args.max_left_representative_exceptions
      ),
      auxiliary_color_by_left_valuation=(
        args.auxiliary_color_by_left_valuation
      ),
      auxiliary_color_left_unit_depth=(
        args.auxiliary_color_left_unit_depth
      ),
      auxiliary_color_affine=args.auxiliary_color_affine,
      fix_auxiliary_color_by_key=args.fix_auxiliary_color_by_key,
      fix_auxiliary_color_one_hot_valuation=(
        args.fix_auxiliary_color_one_hot_valuation
      ),
      recovery_timeout=args.recovery_timeout,
      selector_formulation=args.selector_formulation,
      initial_global_rows=args.initial_global_rows,
    )
  else:
    result = synthesize_existential_modular_multiplication_qubo(
      problem,
      args.auxiliary_bits,
      coefficient_bound=args.coefficient_bound,
      timeout=args.timeout,
      minimize_l1=args.minimize_l1,
      verbose=args.verbose,
      seed=args.seed,
      threads=args.threads,
      soft_memory_limit_gb=args.soft_memory_limit_gb,
      selector_formulation=args.selector_formulation,
      fixed_codebook=(
        problem.canonical_codebook(args.representative_policy)
        if args.representative_policy else None
      ),
    )
  payload = {
    "modulus": args.modulus,
    "target": args.target % args.modulus,
    "gcd_class": gcd_class,
    "unit_lift": unit_lift,
    "left_basis": left_basis,
    "right_basis": right_basis,
    "original_bits": result.n,
    "auxiliary_bits": result.nsubs,
    "status": result.status,
    "message": result.message,
    "representative_policy": args.representative_policy,
    "auxiliary_color_by_left_valuation": (
      args.auxiliary_color_by_left_valuation
    ),
    "auxiliary_color_left_unit_depth": (
      args.auxiliary_color_left_unit_depth
    ),
    "auxiliary_color_affine": args.auxiliary_color_affine,
    "fix_auxiliary_color_by_key": args.fix_auxiliary_color_by_key,
    "fix_auxiliary_color_one_hot_valuation": (
      args.fix_auxiliary_color_one_hot_valuation
    ),
    "seed": args.seed,
    "selector_formulation": args.selector_formulation,
    "initial_global_rows": args.initial_global_rows,
    "coefficients": result.coefficients,
    "zero_witnesses": result.zero_witnesses,
    "candidate_zero_witnesses": result.candidate_zero_witnesses,
  }
  rendered = json.dumps(payload, indent=2)
  print(rendered)
  if args.output:
    with open(args.output, "w", encoding="utf-8") as output:
      output.write(rendered + "\n")


if __name__ == "__main__":
  main()
