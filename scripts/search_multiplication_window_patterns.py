#!/usr/bin/env python3
"""Search tiny carry-aware multiplication windows for reusable QUBO macros."""

from __future__ import annotations

import argparse
from dataclasses import asdict
from itertools import combinations
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo
from compiler.multiplication_window_qubo import (
  make_multiplication_window_relation,
  multiplication_window_candidate_columns,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--first-bits", type=int, default=3)
  parser.add_argument("--second-bits", type=int, default=4)
  parser.add_argument("--start", type=int, required=True)
  parser.add_argument("--stop", type=int, required=True)
  parser.add_argument("--carry-in-bits", type=int, default=0)
  parser.add_argument("--carry-out-bits", type=int, default=0)
  parser.add_argument("--max-auxiliaries", type=int, default=1)
  parser.add_argument("--time-limit", type=float, default=20)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  relation = make_multiplication_window_relation(
    args.first_bits,
    args.second_bits,
    args.start,
    args.stop,
    carry_in_bits=args.carry_in_bits,
    carry_out_bits=args.carry_out_bits,
  )
  candidates = multiplication_window_candidate_columns(relation)
  attempts = []
  solution = None
  for auxiliary_count in range(args.max_auxiliaries + 1):
    for selected in combinations(candidates, auxiliary_count):
      result = synthesize_fixed_witness_qubo(
        relation.table,
        relation.input_count,
        tuple(column for _name, column in selected),
        time_limit=args.time_limit,
        eager_constraints=relation.input_count + auxiliary_count <= 15,
      )
      result_summary = {
        "status": result.status,
        "input_count": result.input_count,
        "auxiliary_count": result.auxiliary_count,
        "iterations": result.iterations,
        "cuts": result.cuts,
        "elapsed": result.elapsed,
        "message": result.message,
      }
      attempt = {
        "signals": [name for name, _column in selected],
        "result": (
          asdict(result) if result.status == "sat" else result_summary
        ),
      }
      attempts.append(attempt)
      print(json.dumps({
        "signals": attempt["signals"],
        "status": result.status,
        "iterations": result.iterations,
        "cuts": result.cuts,
        "seconds": result.elapsed,
      }), flush=True)
      if result.status == "sat":
        solution = attempt
        break
    if solution is not None:
      break
  payload = {
    "format": "cryptoqubo.multiplication-window-pattern-search",
    "relation": {
      "first_bits": relation.first_bits,
      "second_bits": relation.second_bits,
      "start": relation.start,
      "stop": relation.stop,
      "carry_in_bits": relation.carry_in_bits,
      "carry_out_bits": relation.carry_out_bits,
      "variables": relation.variable_names,
      "products": relation.products,
    },
    "candidate_count": len(candidates),
    "attempts": attempts,
    "status": "sat" if solution is not None else "not-found",
    "solution": solution,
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
