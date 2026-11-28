#!/usr/bin/env python3
"""Run the exact direct zero-auxiliary ILP with a catalog warm start."""

from __future__ import annotations

import argparse
from dataclasses import replace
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
  synthesize_existential_modular_multiplication_qubo,
  synthesize_grouped_integer_existential_qubo,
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
  parser.add_argument("--source-modulus", type=int)
  parser.add_argument("--source-target", type=int, default=1)
  parser.add_argument(
    "--initial-json", type=Path,
    help="partial coefficient/fiber incumbent from a compatible search",
  )
  parser.add_argument(
    "--lock-initial-covered", action="store_true",
    help="restrict every initially covered fiber to its current zero rows",
  )
  parser.add_argument("--coefficient-bound", type=int, default=8192)
  parser.add_argument("--timeout", type=float, default=60.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=8.0)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument(
    "--selector-formulation",
    choices=("indicator", "big-m", "mobius-energy"),
    default="indicator",
  )
  parser.add_argument("--continuous-coefficients", action="store_true")
  parser.add_argument(
    "--lp-prefilter",
    action="store_true",
    help="reject with the continuous relaxation before integer solving",
  )
  parser.add_argument("--relaxation-timeout", type=float, default=5.0)
  parser.add_argument(
    "--grouped-discovery",
    action="store_true",
    help=(
      "use the faster sufficient grouped-energy model; a failure is only "
      "not-found, never an infeasibility result"
    ),
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.relaxation_timeout <= 0:
    parser.error("relaxation timeout must be positive")
  if args.lp_prefilter and args.selector_formulation != "big-m":
    parser.error("--lp-prefilter requires --selector-formulation big-m")

  right_basis = args.right_basis or args.left_basis
  problem = ExistentialModularMultiplicationProblem(
    args.modulus, args.target, args.left_basis, right_basis
  )
  initial_coefficients = None
  initial_witnesses = None
  candidate_codebook = None
  if args.lock_initial_covered and args.initial_json is None:
    parser.error("--lock-initial-covered requires --initial-json")
  if args.initial_json is not None and args.source_modulus is not None:
    parser.error("choose either --initial-json or --source-modulus")
  if args.initial_json is not None:
    initial = json.loads(args.initial_json.read_text(encoding="utf-8"))
    if (
        int(initial.get("modulus", -1)) != problem.modulus
        or int(initial.get("target", -1)) % problem.modulus != problem.target
        or tuple(map(int, initial.get("left_basis", ()))) != problem.left_basis
        or tuple(map(int, initial.get("right_basis", ()))) != problem.right_basis
    ):
      raise ValueError("initial JSON does not match the requested problem")
    initial_coefficients = tuple(map(int, initial.get("coefficients", ())))
    expected = problem.n * (problem.n + 1) // 2 + 1
    if len(initial_coefficients) != expected:
      raise ValueError("initial JSON has the wrong coefficient count")
    if max(map(abs, initial_coefficients), default=0) > args.coefficient_bound:
      raise ValueError("coefficient bound excludes the initial JSON")
    # A partial incumbent may cover only some semantic groups.  Start exactly
    # those selectors whose current energy is zero; Gurobi repairs the missing
    # groups while retaining the globally feasible coefficient geometry.
    initial_witnesses = tuple(
      (semantic, zero_rows[0], ())
      for semantic, rows in sorted(problem.semantic_groups().items())
      for zero_rows in [[
        row for row in rows
        if qubo_energy(initial_coefficients, row, ()) == 0
      ]]
      if zero_rows
    )
    if args.lock_initial_covered:
      current_zeros = {
        semantic: tuple(
          row for row in rows
          if qubo_energy(initial_coefficients, row, ()) == 0
        )
        for semantic, rows in problem.semantic_groups().items()
      }
      candidate_codebook = {
        semantic: (
          current_zeros[semantic]
          if current_zeros[semantic] else tuple(rows)
        )
        for semantic, rows in problem.semantic_groups().items()
      }
  if args.source_modulus is not None:
    source = load_modular_cache().get((
      args.source_modulus,
      args.source_target % args.source_modulus,
      False,
    ))
    if source is None:
      raise ValueError("source catalog entry is missing")
    if source[7] or int(source[0]) + int(source[1]) != problem.n:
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

  if args.grouped_discovery:
    if args.continuous_coefficients:
      parser.error(
        "--continuous-coefficients is incompatible with --grouped-discovery"
      )
    result = synthesize_grouped_integer_existential_qubo(
      problem,
      coefficient_bound=args.coefficient_bound,
      timeout=args.timeout,
      threads=args.threads,
      soft_memory_limit_gb=args.soft_memory_limit_gb,
      seed=args.seed,
    )
    if not result.coefficients:
      result = replace(
        result,
        status="not_found",
        message=(
          "the sufficient grouped discovery model found no certificate; "
          "this does not prove the radix infeasible"
        ),
      )
  else:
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
      lp_prefilter=args.lp_prefilter,
      relaxation_timeout=(
        args.relaxation_timeout if args.lp_prefilter else None
      ),
      candidate_codebook=candidate_codebook,
    )
  payload = {
    "search": (
      "grouped-zero-auxiliary-discovery-ilp"
      if args.grouped_discovery
      else "direct-zero-auxiliary-selector-ilp"
    ),
    "source_modulus": args.source_modulus,
    "source_target": args.source_target,
    "initial_json": str(args.initial_json) if args.initial_json else None,
    "initial_covered_fibers": (
      len(initial_witnesses) if initial_witnesses is not None else None
    ),
    "lock_initial_covered": args.lock_initial_covered,
    "selector_formulation": args.selector_formulation,
    "coefficient_bound": args.coefficient_bound,
    "integer_coefficients": not args.continuous_coefficients,
    "grouped_discovery": args.grouped_discovery,
    "lp_prefilter": args.lp_prefilter,
    "relaxation_timeout": (
      args.relaxation_timeout if args.lp_prefilter else None
    ),
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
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
