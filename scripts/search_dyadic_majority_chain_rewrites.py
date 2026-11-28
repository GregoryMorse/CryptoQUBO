#!/usr/bin/env python3
"""Search exact 3-state -> 2-state nested rewrites of the r=12 inverse DAG."""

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
  Signal, lift, verify,
)
from scripts.search_dyadic_majority_cut_rewrites import (  # noqa: E402
  _closure_correct_removals,
)


def _majority(a: int, b: int, c: int) -> int:
  return (a & b) | (a & c) | (b & c)


def search(
    newest_states: int | None = 4,
    include_phases: bool = False,
    time_limit: float = 0.0,
    shard_index: int = 0,
    shard_count: int = 1,
) -> dict:
  exponent, offset, signals = optimized_exponent_eleven_base()
  exponent, offset, signals, _ = lift(exponent, offset, signals, 4)
  verify(exponent, offset, signals)
  state_indices = [i for i, signal in enumerate(signals)
                   if signal.kind != "input"]
  removals = _closure_correct_removals(signals, 3)
  if newest_states is not None:
    allowed = set(state_indices[-newest_states:])
    removals = [removed for removed in removals
                if set(removed).issubset(allowed)]
  total_removals = len(removals)
  removals = [removed for number, removed in enumerate(removals)
              if number % shard_count == shard_index]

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
    raw_indices = [i for i, signal in enumerate(survivors)
                   if signal.kind == "input"]
    anchor = next(i for i in raw_indices if survivors[i].name == "x0")
    others = [i for i in raw_indices if i != anchor]
    known_columns = {signal.column for signal in survivors}
    seen_pairs = set()
    candidate_count = 0
    phase_patterns = (
      ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))
      if include_phases else ((0, 0, 0),)
    )
    mask = (1 << (exponent - 1))
    mask = (1 << mask) - 1
    for first_pair in itertools.combinations(others, 2):
      first_inputs = (anchor, *first_pair)
      for first_phases in phase_patterns:
        first_column = _majority(*(
          survivors[index].column ^ (mask if phase else 0)
          for index, phase in zip(first_inputs, first_phases)
        ))
        if first_column in known_columns:
          continue
        first = Signal(
          "maj(" + ",".join(
            f"{survivors[i].name}^{phase}"
            for i, phase in zip(first_inputs, first_phases)
          ) + ")",
          first_column, 0, "majority", first_inputs, first_phases,
        )
        first_index = len(survivors)
        for third in others:
          second_inputs = (anchor, third, first_index)
          for second_phases in phase_patterns:
            second_column = _majority(
              survivors[anchor].column ^ (
                mask if second_phases[0] else 0
              ),
              survivors[third].column ^ (
                mask if second_phases[1] else 0
              ),
              first_column ^ (mask if second_phases[2] else 0),
            )
            key = (first_column, second_column)
            if second_column in known_columns \
                or second_column == first_column or key in seen_pairs:
              continue
            seen_pairs.add(key)
            second = Signal(
              f"maj({survivors[anchor].name}^{second_phases[0]},"
              f"{survivors[third].name}^{second_phases[1]},"
              f"{first.name}^{second_phases[2]})",
              second_column, 0, "majority", second_inputs, second_phases,
            )
            candidate_count += 1
            tested += 1
            solution = solve_modular_affine_weights(
              exponent, [*survivors, first, second],
            )
            if solution is None:
              if time_limit and time.perf_counter() - started >= time_limit:
                break
              continue
            new_offset, weights = solution
            updated = [
              Signal(signal.name, signal.column, weight, signal.kind,
                     signal.inputs, signal.phases)
              for signal, weight in zip([*survivors, first, second], weights)
            ]
            verify(exponent, new_offset, updated)
            result = {
              "removed_indices": list(removed),
              "removed_names": [signals[index].name for index in removed],
              "replacement": [asdict(updated[-2]), asdict(updated[-1])],
              "offset": new_offset,
              "signals": [asdict(signal) for signal in updated],
              "radix_variables": 2 * (exponent - 1) + sum(
                signal.kind != "input" for signal in updated
              ),
            }
            break
          if result is not None:
            break
        if result is not None:
          break
      if result is not None or (
          time_limit and time.perf_counter() - started >= time_limit
      ):
        break
    per_removal.append({
      "indices": list(removed),
      "names": [signals[index].name for index in removed],
      "candidates_tested": candidate_count,
    })
    if result is not None or (
        time_limit and time.perf_counter() - started >= time_limit
    ):
      break

  elapsed = time.perf_counter() - started
  return {
    "format": "cryptoqubo.dyadic-majority-chain-rewrite.v1",
    "status": "sat" if result is not None else (
      "timeout" if time_limit and elapsed >= time_limit else "exhausted"
    ),
    "scope": {
      "exponent": exponent,
      "source_state_count": len(state_indices),
      "newest_states": newest_states,
      "total_closure_correct_removal_sets": total_removals,
      "closure_correct_removal_sets": len(removals),
      "shard_index": shard_index,
      "shard_count": shard_count,
      "grammar": "g1=M(x0,xi,xj); g2=M(x0,xk,g1)",
      "include_phases": include_phases,
    },
    "tested_candidates": tested,
    "elapsed_seconds": elapsed,
    "per_removal": per_removal,
    "result": result,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--newest-states", type=int, default=4)
  parser.add_argument("--time-limit", type=float, default=0.0)
  parser.add_argument("--include-phases", action="store_true")
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(
    None if args.newest_states == 0 else args.newest_states,
    args.include_phases, args.time_limit, args.shard_index, args.shard_count,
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
