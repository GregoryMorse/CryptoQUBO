#!/usr/bin/env python3
"""Search five-auxiliary descendants of the exact 3-by-3 multiplier QUBO."""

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
from compiler.multiplication_qubo import (
  make_rectangular_multiplication_relation,
  three_by_three_sparse_patch_masks,
)


LABELS = ("p00", "p01", "p02", "p10", "p20", "patched-p12")


def _columns() -> tuple[tuple[int, ...], ...]:
  return tuple(
    tuple((mask >> row) & 1 for row in range(1 << 12))
    for mask in three_by_three_sparse_patch_masks()
  )


def _candidates(mode: str):
  columns = _columns()
  if mode in ("omit", "all"):
    for omitted in range(len(columns)):
      yield (
        f"omit-{LABELS[omitted]}",
        tuple(column for index, column in enumerate(columns) if index != omitted),
        {"operation": "omit", "sources": [LABELS[omitted]]},
      )
  if mode in ("merge", "all"):
    operations = {
      "and": lambda first, second: first & second,
      "or": lambda first, second: first | second,
      "xor": lambda first, second: first ^ second,
    }
    for first, second in combinations(range(len(columns)), 2):
      retained = tuple(
        column for index, column in enumerate(columns)
        if index not in (first, second)
      )
      for operation, function in operations.items():
        merged = tuple(map(function, columns[first], columns[second]))
        yield (
          f"{operation}-{LABELS[first]}-{LABELS[second]}",
          retained + (merged,),
          {
            "operation": operation,
            "sources": [LABELS[first], LABELS[second]],
          },
        )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--mode", choices=("omit", "merge", "all"), default="all")
  parser.add_argument("--start", type=int, default=0)
  parser.add_argument("--stop", type=int)
  parser.add_argument("--candidate-time-limit", type=float, default=30)
  parser.add_argument("--maximum-iterations", type=int, default=1000)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  candidates = tuple(_candidates(args.mode))
  stop = len(candidates) if args.stop is None else min(args.stop, len(candidates))
  if not 0 <= args.start <= stop:
    raise ValueError("invalid candidate slice")

  relation = make_rectangular_multiplication_relation(3, 3)
  attempts = []
  winner = None
  for index in range(args.start, stop):
    label, columns, transformation = candidates[index]
    result = synthesize_fixed_witness_qubo(
      relation,
      12,
      columns,
      time_limit=args.candidate_time_limit,
      maximum_iterations=args.maximum_iterations,
      cut_batch_size=4096,
      minimize_l1=True,
    )
    record = {
      "index": index,
      "label": label,
      "transformation": transformation,
      "status": result.status,
      "iterations": result.iterations,
      "cuts": result.cuts,
      "seconds": result.elapsed,
      "message": result.message,
    }
    attempts.append(record)
    print(json.dumps(record), flush=True)
    if result.status == "sat":
      winner = {
        **record,
        "encoding": asdict(result),
      }
      break

  payload = {
    "format": "cryptoqubo.mul3-five-aux-tile-search",
    "relation": "unsigned-3-by-3-multiplication",
    "auxiliaries": 5,
    "mode": args.mode,
    "candidate_range": [args.start, stop],
    "candidate_count": len(candidates),
    "status": "sat" if winner is not None else "not-found",
    "winner": winner,
    "attempts": attempts,
    "scope_note": (
      "not-found excludes only deletion and pairwise AND/OR/XOR fusion of "
      "the six checked-in witness functions; it is not a five-auxiliary "
      "global lower bound"
    ),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(args.output)


if __name__ == "__main__":
  main()
