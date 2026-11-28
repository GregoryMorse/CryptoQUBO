#!/usr/bin/env python3
"""Test selected multi-bit state refinements for a small multiplier.

Candidate numbers are the stable one-based indices printed by
``automatic_refinement_candidates`` for the requested feature bank.  A set
such as ``328+329`` adds both Boolean columns to the layered carry state.
The trusted acceptance test is the exact finite-state potential verifier;
it does not enumerate the exponentially larger assembled lifted cube.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from time import perf_counter

from compiler.layered_potential_qubo import (
  assemble_layered_potential_qubo,
  automatic_refinement_candidates,
  make_layered_transition_system,
  synthesize_layered_potential,
  verify_layered_potential,
)
from compiler.potential_qubo import discover_block_transition_system

from discover_multiplication_potential import multiplication_relation, layout


def _parse_sets(value: str) -> tuple[tuple[int, ...], ...]:
  result = []
  for item in value.split(","):
    indices = tuple(int(index) for index in item.split("+") if index)
    if not indices or len(set(indices)) != len(indices):
      raise argparse.ArgumentTypeError("each refinement set must be nonempty and unique")
    result.append(indices)
  return tuple(result)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--first-bits", type=int, default=4)
  parser.add_argument("--second-bits", type=int, default=4)
  parser.add_argument("--feature-degree", type=int, default=2)
  parser.add_argument("--include-state-features", action="store_true")
  parser.add_argument("--sets", type=_parse_sets, required=True)
  parser.add_argument("--candidate-time", type=float, default=600)
  parser.add_argument("--feasibility-only", action="store_true")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  relation = multiplication_relation(args.first_bits, args.second_bits)
  source = discover_block_transition_system(
    relation, layout(args.first_bits, args.second_bits)
  )
  candidates = automatic_refinement_candidates(
    source,
    max_feature_degree=args.feature_degree,
    include_state_features=args.include_state_features,
  )
  attempts = []
  solution = None
  started = perf_counter()
  for indices in args.sets:
    if any(not 1 <= index <= len(candidates) for index in indices):
      raise ValueError("a candidate index is outside the generated bank")
    refinements = tuple(candidates[index - 1] for index in indices)
    system = make_layered_transition_system(source, refinements)
    result = synthesize_layered_potential(
      system,
      time_limit=args.candidate_time,
      minimize_l1=not args.feasibility_only,
    )
    attempt = {
      "indices": indices,
      "names": [candidate.name for candidate in refinements],
      "boundary_widths": system.boundary_widths,
      "auxiliary_count": sum(system.boundary_widths[1:-1]),
      "status": result.status,
      "iterations": result.iterations,
      "path_cuts": result.path_cuts,
      "seconds": result.elapsed,
      "message": result.message,
    }
    attempts.append(attempt)
    print(json.dumps(attempt), flush=True)
    if result.status != "sat":
      continue
    valid, message = verify_layered_potential(result)
    if not valid:
      raise AssertionError(message)
    assembled = assemble_layered_potential_qubo(result)
    solution = {
      **attempt,
      "tile_coefficients": result.tile_coefficients,
      "potentials": result.potentials,
      "global_coefficients": assembled.coefficients,
      "auxiliary_truth_columns": assembled.auxiliary_truth_columns,
      "max_abs_coefficient": max(map(abs, assembled.coefficients)),
      "exact_verification": message,
    }
    break

  payload = {
    "first_bits": args.first_bits,
    "second_bits": args.second_bits,
    "candidate_count": len(candidates),
    "attempts": attempts,
    "total_seconds": perf_counter() - started,
    "status": "sat" if solution is not None else "not-found",
    "solution": solution,
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered)
    print(args.output)


if __name__ == "__main__":
  main()
