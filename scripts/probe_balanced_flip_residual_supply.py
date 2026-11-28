#!/usr/bin/env python3
"""Measure exact balanced-flip supply on one remaining SAT master model."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  find_balanced_coordinate_flip_trades,
)
from scripts.search_modular_codebook_cegar import (
  CodebookCegar,
  IncrementalSatCodebookMaster,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("checkpoint", type=Path)
  parser.add_argument("--half-sizes", type=int, nargs="+", default=(3, 4, 5))
  parser.add_argument("--maximum", type=int, default=4096)
  parser.add_argument("--seed", type=int, default=83100)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if args.maximum < 1:
    raise ValueError("maximum must be positive")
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
  master_started = time.monotonic()
  selected = master.solve()
  master_seconds = time.monotonic() - master_started
  if selected is None:
    status = "master_unsat"
    records = []
  else:
    status = "measured"
    codebook = {
      solver.groups[group][0]: solver.lifted[row][0]
      for group, row in enumerate(selected)
    }
    records = []
    for size in sorted(set(args.half_sizes)):
      started = time.monotonic()
      trades = find_balanced_coordinate_flip_trades(
        problem,
        codebook,
        half_sizes=(size,),
        require_complete=False,
        maximum=args.maximum,
      )
      records.append({
        "half_size": size,
        "exact_trades_returned": len(trades),
        "cap": args.maximum,
        "cap_reached": len(trades) == args.maximum,
        "interpretation": (
          f"at least {args.maximum} exact trades"
          if len(trades) == args.maximum else
          f"exactly {len(trades)} trades in this family"
        ),
        "seconds": time.monotonic() - started,
      })
  master.delete()
  result = {
    "format": "cryptoqubo.balanced-flip-residual-supply.v1",
    "checkpoint": args.checkpoint.as_posix(),
    "checkpoint_iterations": saved.get("iterations"),
    "checkpoint_structural_clauses": saved.get("structural_clauses"),
    "modulus": problem.modulus,
    "target": problem.target,
    "status": status,
    "master_seconds": master_seconds,
    "records": records,
    "scope": (
      "Counts apply to one remaining master codebook and the named exact "
      "balanced-flip families. A reached cap is a right-censored lower bound; "
      "an exhausted family count is exact for this codebook, not for all "
      "remaining SAT-master models."
    ),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(result), flush=True)


if __name__ == "__main__":
  main()
