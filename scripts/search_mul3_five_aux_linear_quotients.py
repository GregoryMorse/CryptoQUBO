#!/usr/bin/env python3
"""Exhaust rank-five GF(2) quotients of the exact 3x3 witness codebook."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo
from compiler.multiplication_qubo import (
  make_rectangular_multiplication_relation,
  three_by_three_sparse_patch_masks,
)


def linear_quotient_columns(direction: int) -> tuple[tuple[int, ...], ...]:
  """Return a canonical five-bit linear map with kernel ``direction``."""

  if not 0 < direction < 64:
    raise ValueError("direction must be a nonzero six-bit word")
  source = tuple(
    tuple((mask >> row) & 1 for row in range(1 << 12))
    for mask in three_by_three_sparse_patch_masks()
  )
  pivot = (direction & -direction).bit_length() - 1
  return tuple(
    tuple(
      source[index][row]
      ^ (((direction >> index) & 1) & source[pivot][row])
      for row in range(1 << 12)
    )
    for index in range(6)
    if index != pivot
  )


def _write(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--minimum-weight", type=int, default=1)
  parser.add_argument("--start", type=int, default=0)
  parser.add_argument("--stop", type=int)
  parser.add_argument("--candidate-time-limit", type=float, default=120)
  parser.add_argument("--maximum-iterations", type=int, default=3000)
  parser.add_argument("--output", type=Path, required=True)
  parser.add_argument("--resume", action="store_true")
  args = parser.parse_args()

  directions = tuple(
    direction for direction in range(1, 64)
    if direction.bit_count() >= args.minimum_weight
  )
  stop = len(directions) if args.stop is None else min(args.stop, len(directions))
  if not 0 <= args.start <= stop:
    raise ValueError("invalid direction slice")
  attempts = []
  if args.resume and args.output.exists():
    attempts = list(json.loads(
      args.output.read_text(encoding="utf-8")
    ).get("attempts", ()))
  completed = {int(attempt["direction"]) for attempt in attempts}
  winner = next(
    (attempt for attempt in attempts if attempt.get("status") == "sat"),
    None,
  )
  relation = make_rectangular_multiplication_relation(3, 3)

  for index in range(args.start, stop):
    direction = directions[index]
    if winner is not None or direction in completed:
      continue
    result = synthesize_fixed_witness_qubo(
      relation,
      12,
      linear_quotient_columns(direction),
      time_limit=args.candidate_time_limit,
      maximum_iterations=args.maximum_iterations,
      cut_batch_size=4096,
      minimize_l1=True,
    )
    record = {
      "index": index,
      "direction": direction,
      "direction_bits": f"{direction:06b}",
      "direction_weight": direction.bit_count(),
      "status": result.status,
      "iterations": result.iterations,
      "cuts": result.cuts,
      "seconds": result.elapsed,
      "message": result.message,
      "encoding": asdict(result) if result.status == "sat" else None,
    }
    attempts.append(record)
    if result.status == "sat":
      winner = record
    _write(args.output, {
      "format": "cryptoqubo.mul3-five-aux-linear-quotients.v1",
      "relation": "unsigned-3-by-3-multiplication",
      "auxiliaries": 5,
      "minimum_direction_weight": args.minimum_weight,
      "candidate_range": [args.start, stop],
      "status": "sat" if winner is not None else "in-progress",
      "winner": winner,
      "attempts": attempts,
    })
    print(json.dumps(record), flush=True)

  _write(args.output, {
    "format": "cryptoqubo.mul3-five-aux-linear-quotients.v1",
    "relation": "unsigned-3-by-3-multiplication",
    "auxiliaries": 5,
    "minimum_direction_weight": args.minimum_weight,
    "candidate_range": [args.start, stop],
    "status": "sat" if winner is not None else "not-found",
    "winner": winner,
    "attempts": attempts,
    "scope_note": (
      "not-found excludes every tested rank-five GF(2) quotient of the "
      "checked-in six-witness codebook, not all five-bit codebooks"
    ),
  })
  print(args.output)


if __name__ == "__main__":
  main()
