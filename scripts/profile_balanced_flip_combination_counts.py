#!/usr/bin/env python3
"""Profile exact subset-enumeration sizes for one CEGAR master candidate."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem
from scripts.search_modular_codebook_cegar import (
  CodebookCegar,
  IncrementalSatCodebookMaster,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("checkpoint", type=Path)
  parser.add_argument("--half-sizes", type=int, nargs="+", default=(3, 4, 5))
  parser.add_argument("--seed", type=int, default=83100)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  saved = json.loads(args.checkpoint.read_text(encoding="utf-8"))
  problem = ExistentialModularMultiplicationProblem(
    int(saved["modulus"]),
    int(saved["target"]),
    tuple(map(int, saved["left_basis"])),
    tuple(map(int, saved["right_basis"])),
  )
  semantic_groups = problem.semantic_groups()
  if saved.get("active_pairs") is not None:
    active = tuple(tuple(map(int, pair)) for pair in saved["active_pairs"])
  elif saved.get("active_lefts") is not None:
    lefts = set(map(int, saved["active_lefts"]))
    active = tuple(
      semantic for semantic in sorted(semantic_groups)
      if semantic[0] in lefts
    )
  else:
    active = tuple(sorted(semantic_groups))
  solver = CodebookCegar(
    problem,
    [tuple(map(int, clause)) for clause in saved.get("clauses", ())],
    auxiliary_bits=int(saved.get("auxiliary_bits", 0)),
    seed=args.seed,
    active_semantics=active,
  )
  master = IncrementalSatCodebookMaster(solver)
  selected = master.solve()
  if selected is None:
    raise ValueError("checkpoint master is UNSAT")
  rows = tuple(
    solver.lifted[row][0] for row in selected
  )
  records = []
  for size in sorted(set(args.half_sizes)):
    for coordinate in range(problem.n):
      counts = []
      raw_counts = []
      for bit in (0, 1):
        raw = [row for row in rows if row[coordinate] == bit]
        flippable = [
          row for row in raw
          if not problem.is_valid(
            row[:coordinate]
            + (1 - row[coordinate],)
            + row[coordinate + 1:]
          )
        ]
        raw_counts.append(len(raw))
        counts.append(len(flippable))
      records.append({
        "half_size": size,
        "coordinate": coordinate,
        "raw_side_counts": raw_counts,
        "flippable_side_counts": counts,
        "combination_counts": [
          math.comb(count, size) if count >= size else 0
          for count in counts
        ],
      })
  master.delete()
  result = {
    "format": "cryptoqubo.balanced-flip-combination-profile.v1",
    "checkpoint": args.checkpoint.as_posix(),
    "modulus": problem.modulus,
    "target": problem.target,
    "iterations": saved.get("iterations"),
    "structural_clauses": saved.get("structural_clauses"),
    "records": records,
    "summary_by_half_size": [
      {
        "half_size": size,
        "total_enumerated_subsets_across_coordinates_and_sides": sum(
          sum(record["combination_counts"])
          for record in records
          if record["half_size"] == size
        ),
        "maximum_one_side_combination_count": max(
          max(record["combination_counts"])
          for record in records
          if record["half_size"] == size
        ),
      }
      for size in sorted(set(args.half_sizes))
    ],
    "maximum_combination_count": max(
      count for record in records for count in record["combination_counts"]
    ),
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
