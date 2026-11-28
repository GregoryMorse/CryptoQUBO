#!/usr/bin/env python3
"""Exhaust structural two-bit continuations of the unique five-state core."""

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
from scripts.search_mul4_streaming_continuation import (
  mul4_five_state_continuation_problem,
)


def mul4_structural_candidate_pairs():
  _table, _care, candidates = mul4_five_state_continuation_problem(
    (0, 1, 2, 3, 4)
  )
  return tuple(combinations(range(len(candidates)), 2))


def mul4_learned_candidate_pairs():
  """Return all pairs among the transferred 3x4 learned coordinates."""

  _table, _care, candidates = mul4_five_state_continuation_problem(
    (0, 1, 2, 3, 4), include_learned_candidates=True
  )
  return tuple(combinations(range(20, len(candidates)), 2))


def mul4_cross_candidate_pairs():
  """Return every structural/learned transferred-coordinate pair."""

  _table, _care, candidates = mul4_five_state_continuation_problem(
    (0, 1, 2, 3, 4), include_learned_candidates=True
  )
  return tuple(
    (structural, learned)
    for structural in range(20)
    for learned in range(20, len(candidates))
  )


def _write(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--start", type=int, default=0)
  parser.add_argument("--stop", type=int)
  parser.add_argument("--learned-only", action="store_true")
  parser.add_argument("--cross-only", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if args.learned_only and args.cross_only:
    parser.error("--learned-only and --cross-only are mutually exclusive")
  table, care, candidates = mul4_five_state_continuation_problem(
    (0, 1, 2, 3, 4),
    include_learned_candidates=args.learned_only or args.cross_only,
  )
  if args.cross_only:
    pairs = mul4_cross_candidate_pairs()
  else:
    pairs = (
      mul4_learned_candidate_pairs() if args.learned_only
      else mul4_structural_candidate_pairs()
    )
  stop = len(pairs) if args.stop is None else min(args.stop, len(pairs))
  if not 0 <= args.start <= stop:
    parser.error("invalid pair slice")
  attempts = []
  winner = None
  for index in range(args.start, stop):
    first, second = pairs[index]
    result = synthesize_fixed_witness_qubo(
      table,
      18,
      (candidates[first][1], candidates[second][1]),
      care_mask=care,
      time_limit=180,
      maximum_iterations=1000,
      cut_batch_size=8192,
    )
    record = {
      "index": index,
      "candidate_indices": [first, second],
      "candidate_names": [candidates[first][0], candidates[second][0]],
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
      "format": "cryptoqubo.mul4-five-state-fixed-pairs.v1",
      "range": [args.start, stop],
      "status": "sat" if winner else "in-progress",
      "winner": winner,
      "attempts": attempts,
    })
    print(json.dumps(record), flush=True)
    if winner:
      break
  _write(args.output, {
    "format": "cryptoqubo.mul4-five-state-fixed-pairs.v1",
    "relation": "complete 4x4 high continuation over the unique five-state core",
    "complete_internal_variables": 7,
    "range": [args.start, stop],
    "status": "sat" if winner else "not-found",
    "winner": winner,
    "attempts": attempts,
    "scope_note": (
      "learned 3x4 transfer pairs in this slice"
      if args.learned_only else
      "mixed structural/learned 3x4 pairs in this slice"
      if args.cross_only else
      "structural carry/threshold/partial-product pairs in this slice"
    ),
    "learned_only": args.learned_only,
    "cross_only": args.cross_only,
  })


if __name__ == "__main__":
  main()
