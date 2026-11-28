#!/usr/bin/env python3
"""Test local max-Q2 graph edits of a dyadic template at an odd prime."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.generate_qubo_mod_maxq2_cache import collect_candidates
from scripts.search_joint_maxq2_radix import atomic_json
from scripts.search_maxq2_template_graph_lifts import (
  LiftCandidate,
  candidate_key,
  enumerate_bounded_two_edits,
  enumerate_one_edits,
)
from scripts.search_maxq2_template_radix_labels import energy_support, solve_template


def solve_one(task: tuple[int, int, int, LiftCandidate, float, Path]) -> dict:
  index, modulus, side_width, candidate, timeout, output_dir = task
  result = solve_template(
    modulus, side_width, side_width, candidate.coefficients,
    timeout=timeout, threads=1, seed=2026081500 + index,
    metadata=candidate.as_dict(),
  )
  path = output_dir / f"candidate_{index:03d}.json"
  atomic_json(path, result)
  return {
    "index": index, "status": result["status"],
    "solver_status": result["solver_status"],
    "verified": result["verified"], "path": str(path),
    "zero_support": candidate.zero_count,
    "edits": candidate.as_dict()["edits"],
    "left_basis": result["left_basis"],
    "right_basis": result["right_basis"],
    "elapsed_seconds": result["elapsed_seconds"],
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("target_modulus", type=int, default=23, nargs="?")
  parser.add_argument("--source-modulus", type=int, default=64)
  parser.add_argument("--limit", type=int, default=64)
  parser.add_argument("--workers", type=int, default=32)
  parser.add_argument("--timeout", type=float, default=90.0)
  parser.add_argument("--two-edit-beam", type=int, default=64)
  parser.add_argument("--two-edit-budget", type=int, default=100000)
  parser.add_argument("--output-dir", type=Path, required=True)
  args = parser.parse_args()

  source = collect_candidates()[args.source_modulus][0]
  left_width = len(source["left_basis"])
  right_width = len(source["right_basis"])
  if left_width != right_width:
    parser.error("this focused lane currently requires a balanced template")
  coefficients = tuple(map(int, source["coefficients"]))
  zeros, minimum, maximum = energy_support(
    coefficients, left_width, right_width
  )
  template = {
    "source_modulus": args.source_modulus,
    "source": str(source.get("source")),
    "coefficients": list(coefficients),
    "zero_support_size": len(zeros),
    "minimum_energy": minimum,
    "maximum_energy": maximum,
  }
  required = args.target_modulus - 1
  one, one_stats = enumerate_one_edits(
    [template], width=left_width + right_width, required_zeros=required
  )
  two, two_stats = enumerate_bounded_two_edits(
    [template], width=left_width + right_width, required_zeros=required,
    promising_moves=args.two_edit_beam, budget=args.two_edit_budget,
  )
  distinct: dict[tuple[int, ...], LiftCandidate] = {}
  for candidate in (*one, *two):
    incumbent = distinct.get(candidate.coefficients)
    if incumbent is None or candidate_key(candidate) < candidate_key(incumbent):
      distinct[candidate.coefficients] = candidate
  candidates = sorted(distinct.values(), key=candidate_key)[:args.limit]
  args.output_dir.mkdir(parents=True, exist_ok=True)
  tasks = [
    (index, args.target_modulus, left_width, candidate,
     args.timeout, args.output_dir)
    for index, candidate in enumerate(candidates)
  ]
  records = []
  with ProcessPoolExecutor(max_workers=args.workers) as pool:
    futures = [pool.submit(solve_one, task) for task in tasks]
    for future in as_completed(futures):
      record = future.result()
      records.append(record)
      print(json.dumps(record), flush=True)
  records.sort(key=lambda row: row["index"])
  summary = {
    "format": "cryptoqubo.dyadic-template-graph-lifts.v1",
    "target_modulus": args.target_modulus,
    "source_modulus": args.source_modulus,
    "source_zero_support": len(zeros),
    "one_edit_stats": one_stats, "two_edit_stats": two_stats,
    "candidate_count": len(candidates),
    "counts": {
      status: sum(row["status"] == status for row in records)
      for status in ("sat", "unsat", "unknown")
    },
    "records": records,
  }
  atomic_json(args.output_dir / "summary.json", summary)
  print(json.dumps(summary["counts"], indent=2))


if __name__ == "__main__":
  main()
