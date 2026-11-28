#!/usr/bin/env python3
"""Patch one product witness in the 7-witness 4-by-4 entry macro tile."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path

from compiler.refinement_cegar_qubo import (
  OneBitRefinementConflict,
  synthesize_one_bit_refinement_qubo,
)
from search_mul4_three_column_entry import (
  _product_columns,
  _relation,
)


def _parse_pair(value: str) -> tuple[int, int]:
  result = tuple(int(item) for item in value.split(":"))
  if len(result) != 2:
    raise argparse.ArgumentTypeError("expected FIRST:SECOND")
  return result


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--omitted", type=_parse_pair, default=(1, 3))
  parser.add_argument("--seed", type=int, default=8)
  parser.add_argument("--max-flips", type=int, default=2)
  parser.add_argument("--time-limit", type=float, default=300)
  parser.add_argument("--sat-solver", default="cadical")
  parser.add_argument("--resume", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if any(not 0 <= value < 9 for value in args.omitted):
    raise ValueError("omitted product indices must be in 0..8")
  selected = tuple(value for value in range(9) if value not in args.omitted)
  if args.seed not in selected:
    raise ValueError("the seed must be one of the seven selected products")
  scaffold = tuple(value for value in selected if value != args.seed)
  columns = _product_columns()
  initial_conflicts = ()
  if args.resume is not None:
    saved = json.loads(args.resume.read_text())
    if tuple(saved["omitted"]) != args.omitted or saved["seed"] != args.seed:
      raise ValueError("resume seed family does not match this search")
    initial_conflicts = tuple(
      OneBitRefinementConflict(
        tuple(tuple(choice) for choice in conflict["choices"]),
        tuple(conflict["lower_rows"]),
      )
      for conflict in saved["result"]["conflicts"]
    )
  result = synthesize_one_bit_refinement_qubo(
    _relation,
    13,
    tuple(columns[value] for value in scaffold),
    seed_column=columns[args.seed],
    maximum_seed_distance=args.max_flips,
    initial_conflicts=initial_conflicts,
    sat_solver=args.sat_solver,
    time_limit=args.time_limit,
    progress=lambda kind, event: print(
      json.dumps({"kind": kind, **event}), flush=True
    ),
  )
  payload = {
    "omitted": args.omitted,
    "selected": selected,
    "scaffold": scaffold,
    "seed": args.seed,
    "maximum_seed_distance": args.max_flips,
    "result": asdict(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n")
  print(json.dumps({
    "status": result.status,
    "sat_iterations": result.sat_iterations,
    "coefficient_checks": result.coefficient_checks,
    "conflicts": len(result.conflicts),
    "seconds": result.elapsed,
    "message": result.message,
  }), flush=True)
  print(args.output)


if __name__ == "__main__":
  main()
