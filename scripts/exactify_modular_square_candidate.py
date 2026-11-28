#!/usr/bin/env python3
"""Exactify a retained modular-square witness codebook from a scan record."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularSquareProblem,
  synthesize_existential_modular_multiplication_qubo,
)
from scripts.exactify_fixed_modular_candidate import parse_bounds, save


def retained_candidate(source: dict) -> tuple[dict, dict, list]:
  for record in source.get("records", ()):
    for attempt in reversed(record.get("attempts", ())):
      candidate = attempt.get("candidate_zero_witnesses")
      if candidate:
        return record, attempt, candidate
  raise ValueError("the square scan has no retained candidate codebook")


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("candidate", type=Path)
  parser.add_argument(
    "--coefficient-bounds",
    type=parse_bounds,
    default=(65_536, 1_048_576, 16_777_216),
  )
  parser.add_argument("--timeout-per-bound", type=float, default=3600)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=8.0)
  parser.add_argument("--verbose", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if args.timeout_per_bound <= 0:
    parser.error("timeout per bound must be positive")

  source = json.loads(args.candidate.read_text(encoding="utf-8"))
  if source.get("relation") != "square":
    parser.error("the source is not a modular-square scan")
  try:
    record, source_attempt, candidate = retained_candidate(source)
  except ValueError as error:
    parser.error(str(error))

  problem = ExistentialModularSquareProblem(
    int(source["modulus"]),
    tuple(map(int, record["input_basis"])),
    tuple(map(int, record["output_basis"])),
  )
  auxiliary_bits = int(source_attempt["auxiliary_bits"])
  fixed_codebook = {
    tuple(map(int, semantic)): tuple(map(int, original))
    for semantic, original, _auxiliary in candidate
  }
  fixed_auxiliary_codebook = {
    tuple(map(int, semantic)): tuple(map(int, auxiliary))
    for semantic, _original, auxiliary in candidate
  }

  attempts = []
  result = None
  for offset, bound in enumerate(args.coefficient_bounds):
    result = synthesize_existential_modular_multiplication_qubo(
      problem,
      auxiliary_bits,
      coefficient_bound=bound,
      timeout=args.timeout_per_bound,
      verbose=args.verbose,
      seed=args.seed + offset,
      threads=args.threads,
      soft_memory_limit_gb=args.soft_memory_limit_gb,
      fixed_codebook=fixed_codebook,
      fixed_auxiliary_codebook=fixed_auxiliary_codebook,
    )
    attempts.append({
      "coefficient_bound": bound,
      "status": result.status,
      "message": result.message,
    })
    if result.coefficients:
      break

  assert result is not None
  output_record = {
    "input_basis": problem.input_basis,
    "output_basis": problem.output_basis,
    "auxiliary_bits": (
      auxiliary_bits if result.coefficients else None
    ),
    "coefficients": result.coefficients,
    "zero_witnesses": result.zero_witnesses,
    "candidate_zero_witnesses": candidate,
    "attempts": attempts,
  }
  payload = {
    "relation": "square",
    "modulus": problem.modulus,
    "status": result.status,
    "message": result.message,
    "source_candidate": str(args.candidate),
    "records": [output_record],
  }
  save(args.output, payload)
  print(json.dumps({
    "status": result.status,
    "coefficient_count": len(result.coefficients),
    "attempts": attempts,
    "output": str(args.output),
  }))


if __name__ == "__main__":
  main()
