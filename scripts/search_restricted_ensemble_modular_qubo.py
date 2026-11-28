#!/usr/bin/env python3
"""Exact aux=0 ILP restricted to ensemble-ranked witness candidates."""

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
  synthesize_normalized_existential_modular_multiplication_qubo,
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
  parser.add_argument("--source-moduli", required=True)
  parser.add_argument("--source-target", type=int, default=1)
  parser.add_argument("--top-k", type=int, default=8)
  parser.add_argument(
    "--fixed-source-index",
    type=int,
    help=(
      "retain only the minimum-energy codebook of this zero-based source "
      "index instead of allowing an ensemble mixture"
    ),
  )
  parser.add_argument(
    "--backend",
    choices=("direct", "normalized"),
    default="direct",
  )
  parser.add_argument(
    "--selector-formulation",
    choices=("indicator", "big-m"),
    default="indicator",
  )
  parser.add_argument("--initial-global-rows", type=int, default=4096)
  parser.add_argument("--coefficient-bound", type=int, default=8192)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=16.0)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.top_k < 1:
    parser.error("top-k must be positive")

  right_basis = args.right_basis or args.left_basis
  problem = ExistentialModularMultiplicationProblem(
    args.modulus, args.target, args.left_basis, right_basis
  )
  cache = load_modular_cache()
  source_moduli = tuple(
    int(value) for value in args.source_moduli.split(",") if value
  )
  sources = tuple(
    cache[(modulus, args.source_target % modulus, False)]
    for modulus in source_moduli
  )
  if (
      args.fixed_source_index is not None
      and not 0 <= args.fixed_source_index < len(sources)
  ):
    parser.error("fixed source index is outside the source-moduli list")
  preferred_source = args.fixed_source_index or 0
  if any(
      int(source[0]) + int(source[1]) != problem.n or source[7]
      for source in sources
  ):
    raise ValueError(
      "sources and target must have equal original width and zero auxiliaries"
    )
  source_coefficients = tuple(tuple(source[6]) for source in sources)
  candidate_codebook = {}
  initial_witnesses = []
  for semantic, rows in sorted(problem.semantic_groups().items()):
    rank_sum = {row: 0.0 for row in rows}
    source_minima = []
    for coefficients in source_coefficients:
      ordered = sorted(rows, key=lambda row: (
        qubo_energy(coefficients, row, ()),
        sum(row),
        row,
      ))
      source_minima.append(ordered[0])
      denominator = max(1, len(ordered) - 1)
      for rank, row in enumerate(ordered):
        rank_sum[row] += rank / denominator
    ranked = sorted(rows, key=lambda row: (
      rank_sum[row] / len(source_coefficients),
      sum(row),
      row,
    ))
    # Preserve the ensemble shortlist, but always include the best witness
    # under every individual source.  Most importantly, the MIP start must
    # pair the first source coefficients with a row that is actually minimal
    # under that same source rather than an unrelated ensemble-average row.
    candidate_codebook[semantic] = (
      (source_minima[args.fixed_source_index],)
      if args.fixed_source_index is not None else
      tuple(dict.fromkeys((*source_minima, *ranked[:args.top_k])))
    )
    initial_witnesses.append((
      semantic, source_minima[preferred_source], ()
    ))

  if args.backend == "normalized":
    result = synthesize_normalized_existential_modular_multiplication_qubo(
      problem,
      0,
      timeout=args.timeout,
      threads=args.threads,
      soft_memory_limit_gb=args.soft_memory_limit_gb,
      selector_formulation=args.selector_formulation,
      seed=args.seed,
      initial_global_rows=args.initial_global_rows,
      recovery_timeout=min(300.0, max(30.0, args.timeout)),
      initial_coefficients=source_coefficients[preferred_source],
      initial_zero_witnesses=initial_witnesses,
      candidate_codebook=candidate_codebook,
    )
  else:
    result = synthesize_existential_modular_multiplication_qubo(
      problem,
      0,
      coefficient_bound=args.coefficient_bound,
      timeout=args.timeout,
      threads=args.threads,
      soft_memory_limit_gb=args.soft_memory_limit_gb,
      selector_formulation=args.selector_formulation,
      seed=args.seed,
      initial_coefficients=source_coefficients[preferred_source],
      initial_zero_witnesses=initial_witnesses,
      integer_coefficients=False,
      candidate_codebook=candidate_codebook,
    )
  gcd_class, unit_lift = canonical_modular_target(
    problem.modulus, problem.target
  )
  payload = {
    "search": "restricted-ensemble-direct-zero-auxiliary",
    "source_moduli": list(source_moduli),
    "source_target": args.source_target,
    "fixed_source_index": args.fixed_source_index,
    "top_k": args.top_k,
    "backend": args.backend,
    "selector_formulation": args.selector_formulation,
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
