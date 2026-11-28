#!/usr/bin/env python3
"""Search fixed structural coordinates for a multi-column square window."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo
from compiler.square_window_qubo import (
  make_square_window_relation,
  square_split_carry_bits,
  square_window_candidate_columns,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("width", type=int)
  parser.add_argument("start", type=int)
  parser.add_argument("stop", type=int)
  parser.add_argument("--x-bits", type=int)
  parser.add_argument("--carry-in-bits", type=int, default=0)
  parser.add_argument("--carry-out-bits", type=int, default=0)
  parser.add_argument("--reachable-carry-only", action="store_true")
  parser.add_argument("--candidate-offset", type=int, default=0)
  parser.add_argument("--candidate-limit", type=int)
  parser.add_argument("--attempt-time", type=float, default=15)
  parser.add_argument("--total-time", type=float)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  relation = make_square_window_relation(
    args.width,
    args.start,
    args.stop,
    x_bits=args.x_bits,
    carry_in_bits=args.carry_in_bits,
    carry_out_bits=args.carry_out_bits,
    reachable_carry_only=args.reachable_carry_only,
  )
  candidates = square_window_candidate_columns(relation)
  candidates = candidates[args.candidate_offset:]
  if args.candidate_limit is not None:
    candidates = candidates[:args.candidate_limit]

  started = perf_counter()
  attempts = []
  solution = None
  for index, (name, column) in enumerate(candidates):
    if (
      args.total_time is not None
      and perf_counter() - started >= args.total_time
    ):
      break
    result = synthesize_fixed_witness_qubo(
      relation.table,
      relation.input_count,
      (column,),
      time_limit=args.attempt_time,
      maximum_iterations=500,
      cut_batch_size=2048,
      eager_constraints=True,
    )
    attempt = {
      "index": args.candidate_offset + index,
      "candidate": name,
      "status": result.status,
      "seconds": result.elapsed,
      "cuts": result.cuts,
      "message": result.message,
    }
    attempts.append(attempt)
    print(json.dumps(attempt), flush=True)
    if result.status == "sat":
      coefficients = tuple(map(int, result.coefficients))
      solution = {
        **attempt,
        "column": column,
        "coefficients": coefficients,
        "maximum_absolute_coefficient": max(map(abs, coefficients)),
        "nonzero_coefficients": sum(value != 0 for value in coefficients),
      }
      break

  payload = {
    "format": "cryptoqubo.square-window-rewrite-search",
    "relation": {
      "width": relation.width,
      "start": relation.start,
      "stop": relation.stop,
      "x_bits": relation.x_bits,
      "carry_in_bits": relation.carry_in_bits,
      "carry_out_bits": relation.carry_out_bits,
      "reachable_carry_only": relation.reachable_carry_only,
      "input_count": relation.input_count,
      "true_rows": sum(relation.table),
    },
    "schoolbook_cross_products": relation.width * (relation.width - 1) // 2,
    "split_carry_bits": (
      square_split_carry_bits(relation.width, relation.start)
      if relation.start else 0
    ),
    "candidate_count": len(square_window_candidate_columns(relation)),
    "attempts": attempts,
    "solution": solution,
    "seconds": perf_counter() - started,
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
    print(args.output)


if __name__ == "__main__":
  main()
