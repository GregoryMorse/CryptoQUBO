#!/usr/bin/env python3
"""Search phase/state-refined telescoping QUBOs for small multipliers."""

from __future__ import annotations

import argparse
import json
from itertools import product
from pathlib import Path
from time import perf_counter

from compiler.atom_qubo import evaluate_qubo
from compiler.layered_potential_qubo import (
  assemble_layered_potential_qubo,
  automatic_refinement_candidates,
  layered_auxiliary_truth_columns,
  make_layered_transition_system,
  synthesize_layered_potential,
  verify_layered_potential,
)
from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo
from compiler.potential_qubo import discover_block_transition_system

from discover_multiplication_potential import multiplication_relation, layout


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--first-bits", type=int, default=3)
  parser.add_argument("--second-bits", type=int, default=3)
  parser.add_argument("--max-candidates", type=int, default=251)
  parser.add_argument("--start-candidate", type=int, default=1)
  parser.add_argument("--candidate-indices", type=str)
  parser.add_argument("--candidate-time", type=float, default=10)
  parser.add_argument("--feature-degree", type=int, default=2)
  parser.add_argument("--include-state-features", action="store_true")
  parser.add_argument("--global-fallback", action="store_true")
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
  found = None
  started = perf_counter()
  if args.candidate_indices:
    indices = tuple(int(value) for value in args.candidate_indices.split(","))
  else:
    indices = tuple(range(
      args.start_candidate,
      min(len(candidates), args.start_candidate - 1 + args.max_candidates) + 1,
    ))
  for index in indices:
    candidate = candidates[index - 1]
    layered = make_layered_transition_system(source, (candidate,))
    result = synthesize_layered_potential(
      layered,
      time_limit=args.candidate_time,
      minimize_l1=not args.feasibility_only,
    )
    global_result = None
    if result.status != "sat" and args.global_fallback:
      global_result = synthesize_fixed_witness_qubo(
        relation,
        source.layout.input_count,
        layered_auxiliary_truth_columns(layered),
        time_limit=args.candidate_time,
        cut_batch_size=1024,
      )
    attempts.append({
      "index": index,
      "name": candidate.name,
      "boundary": candidate.boundary,
      "split_groups": candidate.split_groups,
      "balance": candidate.balance,
      "status": result.status,
      "iterations": result.iterations,
      "path_cuts": result.path_cuts,
      "seconds": result.elapsed,
      "global_status": None if global_result is None else global_result.status,
      "global_iterations": (
        None if global_result is None else global_result.iterations
      ),
      "global_cuts": None if global_result is None else global_result.cuts,
      "global_seconds": None if global_result is None else global_result.elapsed,
    })
    print(
      f"{index}/{len(candidates)} "
      f"{candidate.name}: {result.status} "
      f"({result.elapsed:.3f}s, cuts={result.path_cuts})"
      + ("" if global_result is None else
         f" global={global_result.status} ({global_result.elapsed:.3f}s)"),
      flush=True,
    )
    if result.status == "sat":
      found = (candidate, result)
      break
    if global_result is not None and global_result.status == "sat":
      found = (candidate, global_result)
      break

  payload = {
    "first_bits": args.first_bits,
    "second_bits": args.second_bits,
    "candidate_count": len(candidates),
    "attempts": attempts,
    "total_seconds": perf_counter() - started,
    "status": "sat" if found else "not-found",
  }
  if found is not None:
    candidate, certificate = found
    if hasattr(certificate, "tile_coefficients"):
      assert verify_layered_potential(certificate)[0]
      assembled = assemble_layered_potential_qubo(certificate)
      solution_kind = "layered-potential"
      tile_coefficients = certificate.tile_coefficients
      potentials = certificate.potentials
    else:
      solution_kind = "global-exposure"
      tile_coefficients = None
      potentials = None
      assembled = type("Assembled", (), {
        "input_count": certificate.input_count,
        "auxiliary_count": certificate.auxiliary_count,
        "coefficients": certificate.coefficients,
        "auxiliary_truth_columns": certificate.auxiliary_truth_columns,
      })()
    lifted_rows = 0
    for original in product((0, 1), repeat=assembled.input_count):
      energies = tuple(
        evaluate_qubo(assembled.coefficients, original + auxiliary)
        for auxiliary in product((0, 1), repeat=assembled.auxiliary_count)
      )
      if min(energies) < 0 or ((min(energies) == 0) != relation(*original)):
        raise AssertionError(f"exhaustive verification failed at {original}")
      lifted_rows += len(energies)
    payload["solution"] = {
      "refinement": candidate.name,
      "kind": solution_kind,
      "boundary_widths": layered.boundary_widths,
      "auxiliary_count": assembled.auxiliary_count,
      "tile_coefficients": tile_coefficients,
      "potentials": potentials,
      "global_coefficients": assembled.coefficients,
      "auxiliary_truth_columns": assembled.auxiliary_truth_columns,
      "lifted_rows_checked": lifted_rows,
      "max_abs_coefficient": max(map(abs, assembled.coefficients)),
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
