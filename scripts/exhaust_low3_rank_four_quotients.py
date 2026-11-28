#!/usr/bin/env python3
"""Exhaust linear rank-four quotients of the exact five-state low3 core."""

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
from scripts.search_low3_multiplication_state_core import (
  low3_multiplication_problem,
  low3_rank_four_quotient_columns,
)


def _write(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--start", type=int, default=1)
  parser.add_argument("--stop", type=int, default=32)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 1 <= args.start <= args.stop <= 32:
    parser.error("direction range must lie in [1,32]")
  table, _columns = low3_multiplication_problem()
  attempts = []
  winner = None
  for direction in range(args.start, args.stop):
    result = synthesize_fixed_witness_qubo(
      table,
      9,
      low3_rank_four_quotient_columns(direction),
      time_limit=120,
      maximum_iterations=1000,
      cut_batch_size=4096,
    )
    record = {
      "direction": direction,
      "direction_bits": f"{direction:05b}",
      "status": result.status,
      "iterations": result.iterations,
      "cuts": result.cuts,
      "elapsed": result.elapsed,
      "encoding": asdict(result) if result.status == "sat" else None,
    }
    attempts.append(record)
    if result.status == "sat":
      winner = record
    _write(args.output, {
      "format": "cryptoqubo.low3-rank-four-quotients.v1",
      "parent_kernel": 29,
      "range": [args.start, args.stop],
      "status": "sat" if winner else "in-progress",
      "winner": winner,
      "attempts": attempts,
    })
    print(json.dumps(record), flush=True)
    if winner:
      break
  _write(args.output, {
    "format": "cryptoqubo.low3-rank-four-quotients.v1",
    "relation": "low3 = (a3*b3) mod 8",
    "parent_kernel": 29,
    "range": [args.start, args.stop],
    "status": "sat" if winner else "not-found",
    "winner": winner,
    "attempts": attempts,
    "scope_note": "linear quotients of the installed five-state codebook only",
  })


if __name__ == "__main__":
  main()
