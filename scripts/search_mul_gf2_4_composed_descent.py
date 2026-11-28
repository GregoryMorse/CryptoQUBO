#!/usr/bin/env python3
"""Delete variables from the exact 20-auxiliary GF(2^4) multiplier."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from compiler.gf2_circuit_qubo import mul_gf2_4_composed_qubo
from compiler.gf2_multiplication_qubo import make_mul_gf2_4_relation
from compiler.scalable_relation_exposure_qubo import (
  synthesize_scalable_fixed_relation_qubo,
)


def _bits(value: int, width: int) -> tuple[int, ...]:
  return tuple((value >> shift) & 1 for shift in reversed(range(width)))


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--omit", action="append", default=[])
  parser.add_argument("--scan-single-deletions", action="store_true")
  parser.add_argument("--time-limit", type=float, default=120)
  parser.add_argument("--separator-time-limit", type=float, default=30)
  parser.add_argument("--separation-batch-size", type=int, default=1)
  parser.add_argument(
    "--separation-neighborhood-radius", type=int, default=1
  )
  parser.add_argument("--maximum-iterations", type=int, default=500)
  parser.add_argument(
    "--output",
    type=Path,
    default=Path(
      "research_results/atom_qubo/mul-gf2-4-composed-descent.json"
    ),
  )
  args = parser.parse_args()

  encoding = mul_gf2_4_composed_qubo()
  relation = make_mul_gf2_4_relation()
  table = []
  assignments = []
  for row in range(1 << 12):
    semantic = _bits(row, 12)
    valid = relation(*semantic)
    table.append(valid)
    assignments.append(
      encoding.satisfying_assignment(semantic[:8]) if valid else None
    )
  columns = {
    name: [
      0 if assignment is None else assignment[name]
      for assignment in assignments
    ]
    for name in encoding.auxiliary_variables
  }
  terms = {
    (first, second): value
    for first, second, value in encoding.terms
  }

  def projected_coefficients(auxiliary_names):
    names = encoding.semantic_variables + tuple(auxiliary_names)
    result = [encoding.constant]
    result.extend(terms.get((name, name), 0) for name in names)
    result.extend(
      terms.get(tuple(sorted((names[first], names[second]))), 0)
      for first in range(len(names))
      for second in range(first + 1, len(names))
    )
    return tuple(result)

  if args.scan_single_deletions:
    requests = [(name,) for name in encoding.auxiliary_variables]
  else:
    unknown = set(args.omit) - set(encoding.auxiliary_variables)
    if unknown:
      parser.error(f"unknown auxiliary names: {sorted(unknown)}")
    requests = [tuple(args.omit)]

  results = []
  for omitted in requests:
    remaining = tuple(
      name for name in encoding.auxiliary_variables
      if name not in omitted
    )
    last_report = -1

    def progress(statistics):
      nonlocal last_report
      elapsed = int(float(statistics["elapsed"]))
      if elapsed // 10 <= last_report:
        return
      last_report = elapsed // 10
      print(json.dumps({
        "omitted": omitted,
        **statistics,
      }, sort_keys=True), flush=True)

    result = synthesize_scalable_fixed_relation_qubo(
      table,
      12,
      tuple(columns[name] for name in remaining),
      initial_coefficients=projected_coefficients(remaining),
      time_limit=args.time_limit,
      separator_time_limit=args.separator_time_limit,
      separation_batch_size=args.separation_batch_size,
      separation_neighborhood_radius=args.separation_neighborhood_radius,
      maximum_iterations=args.maximum_iterations,
      progress=progress,
    )
    results.append({
      "omitted": list(omitted),
      "remaining": list(remaining),
      "status": result.status,
      "message": result.message,
      "elapsed": result.elapsed,
      "iterations": result.iterations,
      "cuts": result.cuts,
      "separator_calls": result.separator_calls,
      "coefficients": (
        list(result.coefficients)
        if result.coefficients is not None else None
      ),
      "cut_row_indices": list(result.cut_row_indices),
    })
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({
      "relation": "mul_gf2_4",
      "source_auxiliary_count": 20,
      "results": results,
    }, indent=2) + "\n")
    print(json.dumps({
      key: results[-1][key]
      for key in (
        "omitted", "status", "elapsed", "iterations",
        "cuts", "separator_calls",
      )
    }, sort_keys=True), flush=True)
    if result.status == "sat":
      break


if __name__ == "__main__":
  main()
