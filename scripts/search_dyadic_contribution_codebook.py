#!/usr/bin/env python3
"""Compress the r=10 six-state decoder through its 4-bit contribution code.

The verified six-state leaf realizes only sixteen distinct weighted state
contributions, all multiples of 64 modulo 1024.  Their quotient in Z/16 is
therefore an exact four-bit decoder state.  This script tests its fixed graph
directly (22 total radix variables), or learns one additional latent bit by
alternating exposure (23 total radix variables).
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.alternating_relation_exposure_qubo import search_alternating_relation_qubo  # noqa: E402
from compiler.global_exposure_qubo import (  # noqa: E402
  synthesize_fixed_witness_qubo, verify_fixed_witness_qubo,
)
from scripts.search_dyadic_majority_cut_rewrites import _build_verified_source  # noqa: E402


def _target():
  _exponent, offset, source = _build_verified_source(10)
  inputs = tuple(signal for signal in source if signal.kind == "input")
  states = tuple(signal for signal in source if signal.kind != "input")
  if any(signal.weight % 64 for signal in states):
    raise AssertionError("state contribution is not 64-quantized")
  table = [False] * (1 << 13)
  codes = []
  for input_word in range(1 << 9):
    contribution = sum(
      ((signal.column >> input_word) & 1) * signal.weight
      for signal in states
    ) % 1024
    code = contribution // 64
    codes.append(code)
    table[(input_word << 4) | code] = True
  seed_columns = []
  for signal in states:
    seed_columns.append(tuple(
      (signal.column >> (word >> 4)) & 1 for word in range(1 << 13)
    ))
  return tuple(table), tuple(codes), seed_columns, offset, inputs, states


def run(args) -> dict:
  table, codes, seed_columns, offset, inputs, states = _target()
  common = {
    "format": "cryptoqubo.dyadic-contribution-codebook.v1",
    "exponent": 10,
    "modulus": 1024,
    "decoder_offset": offset,
    "decoder_input_weights": [signal.weight for signal in inputs],
    "decoder_state_weights": [512, 256, 128, 64],
    "distinct_source_state_words": len(set(
      sum(((signal.column >> row) & 1) << (len(states) - 1 - index)
          for index, signal in enumerate(states)) for row in range(512)
    )),
    "distinct_weighted_contributions": len(set(codes)),
    "auxiliary_count": args.auxiliary_count,
    "total_radix_variables": 18 + 4 + args.auxiliary_count,
  }
  if args.auxiliary_count == 0:
    encoding = synthesize_fixed_witness_qubo(
      table, 13, (), time_limit=args.timeout,
      maximum_iterations=args.maximum_iterations,
      cut_batch_size=args.separation_batch_size,
      eager_constraints=args.eager, threads=args.threads,
    )
    verified, message = verify_fixed_witness_qubo(table, encoding)
    return {
      **common, "status": encoding.status,
      "verified": verified,
      "coefficients": (list(encoding.coefficients)
                       if encoding.coefficients else None),
      "maximum_absolute_coefficient": (
        max(map(abs, encoding.coefficients)) if encoding.coefficients else None
      ),
      "nnz": (sum(value != 0 for value in encoding.coefficients)
              if encoding.coefficients else None),
      "message": message,
      "elapsed_seconds": encoding.elapsed,
    }
  if args.auxiliary_count != 1:
    raise ValueError("the first audited contribution frontier uses zero or one latent bit")
  initial = None
  if args.seed_state >= 0:
    initial = (seed_columns[args.seed_state],)
  searched = search_alternating_relation_qubo(
    table, 13, 1,
    initial_auxiliary_truth_columns=initial,
    time_limit=args.timeout,
    maximum_iterations=args.maximum_iterations,
    separation_batch_size=args.separation_batch_size,
    separation_rounds_per_iteration=args.separation_rounds,
    perturb_groups=args.perturb_groups,
    top_k=args.top_k,
    seed=args.seed,
    threads=args.threads,
    stable_separation=args.stable_separation,
    exactification_time_limit=max(30.0, args.timeout / 2),
  )
  encoding = searched.encoding
  verified = False
  message = searched.message
  if encoding is not None:
    verified, message = verify_fixed_witness_qubo(table, encoding)
  return {
    **common,
    "status": searched.status,
    "verified": verified,
    "seed_state": args.seed_state,
    "coefficients": (list(encoding.coefficients)
                     if encoding and encoding.coefficients else None),
    "auxiliary_truth_columns": (
      [list(column) for column in searched.auxiliary_truth_columns]
      if searched.auxiliary_truth_columns else None
    ),
    "maximum_absolute_coefficient": (
      max(map(abs, encoding.coefficients))
      if encoding and encoding.coefficients else None
    ),
    "nnz": (
      sum(value != 0 for value in encoding.coefficients)
      if encoding and encoding.coefficients else None
    ),
    "iterations": searched.iterations,
    "active_rows": searched.active_rows,
    "best_violation": searched.best_violation,
    "history": list(searched.history),
    "message": message,
    "elapsed_seconds": searched.elapsed,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--auxiliary-count", type=int, choices=(0, 1), default=1)
  parser.add_argument("--seed-state", type=int, default=-1,
                      help="-1=random, or one of the six source state coordinates")
  parser.add_argument("--timeout", type=float, default=300)
  parser.add_argument("--maximum-iterations", type=int, default=1000)
  parser.add_argument("--separation-batch-size", type=int, default=4096)
  parser.add_argument("--separation-rounds", type=int, default=4)
  parser.add_argument("--perturb-groups", type=int, default=16)
  parser.add_argument("--top-k", type=int, default=16)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=20260818)
  parser.add_argument("--stable-separation", action="store_true")
  parser.add_argument("--eager", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if args.seed_state >= 6:
    parser.error("--seed-state must be -1 or 0..5")
  payload = run(args)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload.get(key) for key in (
    "status", "verified", "total_radix_variables",
    "maximum_absolute_coefficient", "nnz", "iterations",
    "best_violation", "elapsed_seconds",
  )}))


if __name__ == "__main__":
  main()
