#!/usr/bin/env python3
"""Exact cut rewriting around the verified compact dyadic inverse DAG.

The global bounded-depth dictionary search has no usable incumbent and omits
the depth-three cell already present in the best r=12 construction.  This
program instead starts from that verified construction and asks a much smaller
question: can an upward-closed pair of existing state nodes be replaced by one
AND/majority cell over the surviving DAG while retaining an affine inverse
decoder modulo 2**r?

Every candidate is checked by the exact 2-adic affine solver and every emitted
identity is exhaustively verified.  Failure is only failure of this explicitly
enumerated rewrite neighbourhood, not a lower bound on arbitrary QUBOs.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict
import itertools
import json
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.derive_dyadic_compact_state_lift import (  # noqa: E402
  optimized_exponent_eleven_base, solve_modular_affine_weights,
)
from scripts.derive_dyadic_quadratic_gate_lift import (  # noqa: E402
  Signal, _base, lift, verify,
)


def _build_verified_source(exponent: int) -> tuple[int, int, list[Signal]]:
  if exponent == 12:
    current, offset, signals = optimized_exponent_eleven_base()
    current, offset, signals, _ = lift(current, offset, signals, 4)
  elif exponent == 11:
    current, offset, signals = optimized_exponent_eleven_base()
  elif 7 <= exponent <= 10:
    current, offset, signals = _base()
    while current < exponent:
      current, offset, signals, _ = lift(current, offset, signals, 10)
  else:
    raise ValueError("supported source exponents are 7 through 12")
  verify(current, offset, signals)
  return current, offset, signals


def _closure_correct_removals(
    signals: list[Signal], count: int,
) -> list[tuple[int, ...]]:
  """Return state removals whose complement remains dependency closed."""
  states = tuple(i for i, signal in enumerate(signals)
                 if signal.kind != "input")
  results = []
  for removed in itertools.combinations(states, count):
    removed_set = set(removed)
    if any(
        parent in removed_set
        for index, signal in enumerate(signals)
        if index not in removed_set
        for parent in signal.inputs
    ):
      continue
    results.append(removed)
  return results


def _candidate_cells(
    signals: list[Signal], rows: int, include_and: bool,
    include_phases: bool, include_majority: bool = True,
):
  mask = (1 << rows) - 1
  seen = set(signal.column for signal in signals)
  phases2 = tuple(itertools.product((0, 1), repeat=2)) \
    if include_phases else ((0, 0),)
  phases3 = tuple(itertools.product((0, 1), repeat=3)) \
    if include_phases else ((0, 0, 0),)
  if include_and:
    for chosen in itertools.combinations(range(len(signals)), 2):
      raw = tuple(signals[index].column for index in chosen)
      for phases in phases2:
        a, b = tuple(column ^ (mask if phase else 0)
                     for column, phase in zip(raw, phases))
        column = a & b
        if column in seen:
          continue
        seen.add(column)
        yield Signal(
          "and(" + ",".join(
            f"{signals[index].name}^{phase}"
            for index, phase in zip(chosen, phases)
          ) + ")",
          column, 0, "and", chosen, phases,
        )
  if not include_majority:
    return
  for chosen in itertools.combinations(range(len(signals)), 3):
    raw = tuple(signals[index].column for index in chosen)
    for phases in phases3:
      a, b, c = tuple(column ^ (mask if phase else 0)
                      for column, phase in zip(raw, phases))
      column = (a & b) | (a & c) | (b & c)
      if column in seen:
        continue
      seen.add(column)
      yield Signal(
        "maj(" + ",".join(
          f"{signals[index].name}^{phase}"
          for index, phase in zip(chosen, phases)
        ) + ")",
        column, 0, "majority", chosen, phases,
      )


def search(
    exponent: int = 12,
    removal_count: int = 2,
    newest_states: int | None = 4,
    include_and: bool = False,
    include_phases: bool = True,
    time_limit: float = 0.0,
    shard_index: int = 0,
    shard_count: int = 1,
    only_and: bool = False,
) -> dict:
  exponent, offset, signals = _build_verified_source(exponent)
  rows = 1 << (exponent - 1)
  removals = _closure_correct_removals(signals, removal_count)
  if newest_states is not None:
    state_indices = [i for i, signal in enumerate(signals)
                     if signal.kind != "input"]
    allowed = set(state_indices[-newest_states:])
    removals = [removed for removed in removals
                if set(removed).issubset(allowed)]
  total_removals = len(removals)
  removals = [removed for index, removed in enumerate(removals)
              if index % shard_count == shard_index]

  started = time.perf_counter()
  tested = 0
  result = None
  per_removal = []
  for removed in removals:
    survivor_indices = [i for i in range(len(signals)) if i not in removed]
    old_to_new = {old: new for new, old in enumerate(survivor_indices)}
    survivors = [
      Signal(
        signals[old].name, signals[old].column, signals[old].weight,
        signals[old].kind,
        tuple(old_to_new[parent] for parent in signals[old].inputs),
        signals[old].phases,
      )
      for old in survivor_indices
    ]
    candidate_count = 0
    for candidate in _candidate_cells(
        survivors, rows, include_and or only_and, include_phases,
        not only_and,
    ):
      candidate_count += 1
      tested += 1
      solution = solve_modular_affine_weights(
        exponent, [*survivors, candidate],
      )
      if solution is None:
        if time_limit and time.perf_counter() - started >= time_limit:
          break
        continue
      new_offset, weights = solution
      updated = [
        Signal(signal.name, signal.column, weight, signal.kind,
               signal.inputs, signal.phases)
        for signal, weight in zip([*survivors, candidate], weights)
      ]
      verify(exponent, new_offset, updated)
      result = {
        "removed_indices": list(removed),
        "removed_names": [signals[index].name for index in removed],
        "replacement": asdict(updated[-1]),
        "offset": new_offset,
        "signals": [asdict(signal) for signal in updated],
        "radix_variables": 2 * (exponent - 1) + sum(
          signal.kind != "input" for signal in updated
        ),
      }
      break
    per_removal.append({
      "indices": list(removed),
      "names": [signals[index].name for index in removed],
      "candidates_tested": candidate_count,
    })
    if result is not None:
      break
    if time_limit and time.perf_counter() - started >= time_limit:
      break

  elapsed = time.perf_counter() - started
  return {
    "format": "cryptoqubo.dyadic-majority-cut-rewrite.v1",
    "status": "sat" if result is not None else (
      "timeout" if time_limit and elapsed >= time_limit else "exhausted"
    ),
    "scope": {
      "exponent": exponent,
      "source_state_count": sum(s.kind != "input" for s in signals),
      "removal_count": removal_count,
      "newest_states": newest_states,
      "include_and": include_and,
      "include_phases": include_phases,
      "only_and": only_and,
      "closure_correct_removal_sets": len(removals),
      "total_closure_correct_removal_sets": total_removals,
      "shard_index": shard_index,
      "shard_count": shard_count,
    },
    "tested_candidates": tested,
    "elapsed_seconds": elapsed,
    "per_removal": per_removal,
    "result": result,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--exponent", type=int, default=12)
  parser.add_argument("--removal-count", type=int, default=2)
  parser.add_argument("--newest-states", type=int, default=4,
                      help="restrict removals to newest N states; 0 means all")
  parser.add_argument("--include-and", action="store_true")
  parser.add_argument("--only-and", action="store_true")
  parser.add_argument("--no-phases", action="store_true")
  parser.add_argument("--time-limit", type=float, default=0.0)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(
    args.exponent,
    args.removal_count,
    None if args.newest_states == 0 else args.newest_states,
    args.include_and,
    not args.no_phases,
    args.time_limit,
    args.shard_index,
    args.shard_count,
    args.only_and,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "status": payload["status"],
    "tested_candidates": payload["tested_candidates"],
    "elapsed_seconds": payload["elapsed_seconds"],
    "radix_variables": (
      payload["result"]["radix_variables"] if payload["result"] else None
    ),
  }))


if __name__ == "__main__":
  main()
