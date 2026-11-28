#!/usr/bin/env python3
"""Search the observed sparse three-coordinate Hensel tile at the next width."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  verify_existential_modular_multiplication_qubo,
)
from scripts.exactify_fixed_modular_candidate import (
  lazy_fixed_codebook_integer_qubo,
)
from scripts.search_power_two_three_digit_hensel_lift import (
  lifted_codebook,
  parse_indices,
  transition_tile_coefficients,
)


def triples(core):
  return tuple(
    (positive, *negative)
    for positive in core
    for negative in itertools.combinations(
      (value for value in core if value != positive), 2,
    )
  )


def atomic_json(path: Path, payload) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--source-exponent", type=int, default=8)
  parser.add_argument("--lift-indices", type=parse_indices, default=())
  parser.add_argument(
    "--core-indices", type=parse_indices, default=(11, 12, 13, 14, 15),
  )
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--timeout-per-triple", type=float, default=60)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--seed", type=int, default=20260815)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=16)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shard_count:
    parser.error("shard-index must lie in [0, shard-count)")

  parent, _parent_q, target, _codebook, candidate_groups = lifted_codebook(
    args.source_exponent, ("any", ()), args.lift_indices,
  )
  candidates = triples(args.core_indices)
  selected = candidates[args.shard_index::args.shard_count]
  attempts = []
  payload = {
    "format": "cryptoqubo.power-two-transition-tile-portfolio.v1",
    "source_modulus": parent.modulus,
    "modulus": target.modulus,
    "target": 1,
    "left_basis": list(target.left_basis),
    "right_basis": list(target.right_basis),
    "radix_variables": target.n,
    "auxiliary_bits": 0,
    "coefficient_bound": 2,
    "lift_indices": list(args.lift_indices),
    "core_indices": list(args.core_indices),
    "shard_index": args.shard_index,
    "shard_count": args.shard_count,
    "candidate_count": len(selected),
    "attempts": attempts,
    "status": "running",
  }
  atomic_json(args.output, payload)
  for offset, triple in enumerate(selected):
    result = lazy_fixed_codebook_integer_qubo(
      target, None, candidate_groups=candidate_groups,
      coefficient_bound=2, timeout=args.timeout_per_triple,
      seed=args.seed + offset, threads=args.threads,
      soft_memory_limit_gb=args.soft_memory_limit_gb,
      initial_rows=4096, separation_batch=4096,
      fixed_coefficients=transition_tile_coefficients(
        parent, target, triple,
      ),
    )
    verified = False
    message = result.message
    if result.coefficients:
      verified, message, _witnesses = (
        verify_existential_modular_multiplication_qubo(
          target, result.coefficients, 0,
        )
      )
      if not verified:
        raise AssertionError(message)
    attempts.append({
      "triple": list(triple),
      "status": result.status,
      "verified": verified,
      "message": message,
      "coefficients": list(result.coefficients),
      "max_abs_coefficient": (
        max(map(abs, result.coefficients), default=0)
        if result.coefficients else None
      ),
      "nnz": sum(value != 0 for value in result.coefficients),
    })
    payload["status"] = "sat" if verified else "running"
    atomic_json(args.output, payload)
    print(json.dumps({
      "shard": args.shard_index, "triple": triple,
      "status": result.status, "verified": verified,
    }), flush=True)
    if verified:
      break
  if payload["status"] != "sat":
    payload["status"] = (
      "closed_without_sat" if all(
        attempt["status"] == "unsat" for attempt in attempts
      ) else "completed_with_unknowns"
    )
  atomic_json(args.output, payload)


if __name__ == "__main__":
  main()
