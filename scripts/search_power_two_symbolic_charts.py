#!/usr/bin/env python3
"""Fresh high-width symbolic search for sparse 2-adic inverse charts.

Unlike the nested-lift experiment, this search is allowed to retune every
odd direction multiplier at each exponent.  Exact mixed finite differences
are enumerated only for valuation-admissible distinct-part masks, so widths
beyond the dense truth-table frontier remain practical.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import random
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import _majority_optimized_inverse_dag_spec
from scripts.search_power_two_inverse_charts import compiled_metrics, known_chart


def directions_from_multipliers(
    exponent: int, multipliers: tuple[int, ...]
) -> tuple[int, ...]:
  modulus = 1 << exponent
  return tuple(
    ((1 << (index + 1)) * odd) % modulus
    for index, odd in enumerate(multipliers)
  )


def multipliers_from_directions(
    exponent: int, directions: tuple[int, ...]
) -> tuple[int, ...]:
  return tuple(
    (direction >> (index + 1))
    % (1 << (exponent - index - 1))
    for index, direction in enumerate(directions)
  )


def score(exponent: int, multipliers: tuple[int, ...]) -> tuple[int, int, int]:
  directions = directions_from_multipliers(exponent, multipliers)
  singletons, monomials, majorities = _majority_optimized_inverse_dag_spec(
    exponent, directions
  )
  return (
    1 + len(singletons) + len(monomials) + len(majorities),
    len(monomials),
    sum(len(bits) for bits, _weight in monomials),
  )


def candidate_pool(exponent: int, index: int, limit: int) -> tuple[int, ...]:
  period = 1 << (exponent - index - 1)
  values = tuple(range(1, period, 2))
  if len(values) <= 2 * limit:
    return values
  return tuple(dict.fromkeys((*values[:limit], *values[-limit:])))


def descent(
    exponent: int,
    initial: tuple[int, ...],
    *,
    sweeps: int,
    candidate_limit: int,
    coordinate_count: int,
    rng: random.Random,
) -> tuple[tuple[int, ...], tuple[int, int, int], int]:
  current = list(initial)
  best = score(exponent, tuple(current))
  evaluations = 1
  for _sweep in range(sweeps):
    improved = False
    order = list(range(min(coordinate_count, exponent - 1)))
    rng.shuffle(order)
    for index in order:
      retained = current[index]
      coordinate_best = best
      candidates = list(candidate_pool(exponent, index, candidate_limit))
      rng.shuffle(candidates)
      for candidate in candidates:
        if candidate == retained:
          continue
        current[index] = candidate
        candidate_score = score(exponent, tuple(current))
        evaluations += 1
        if candidate_score < coordinate_best:
          retained = candidate
          coordinate_best = candidate_score
      current[index] = retained
      if coordinate_best < best:
        best = coordinate_best
        improved = True
    if not improved:
      break
  return tuple(current), best, evaluations


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("exponent", type=int)
  parser.add_argument("--sweeps", type=int, default=2)
  parser.add_argument("--candidate-limit", type=int, default=8)
  parser.add_argument("--restarts", type=int, default=1)
  parser.add_argument(
    "--coordinate-count",
    type=int,
    default=1 << 30,
    help="retune only this many lowest-valuation directions",
  )
  parser.add_argument("--seed", type=int, default=20260806)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if not 7 <= args.exponent <= 30:
    parser.error("require 7 <= exponent <= 30")
  rng = random.Random(args.seed)
  standard = tuple(1 << index for index in range(1, args.exponent))
  retained = known_chart(args.exponent) or standard
  starts = [multipliers_from_directions(args.exponent, retained)]
  for _restart in range(args.restarts):
    starts.append(tuple(
      rng.choice(candidate_pool(args.exponent, index, args.candidate_limit))
      for index in range(args.exponent - 1)
    ))
  started = time.perf_counter()
  rows = []
  evaluations = 0
  for number, initial in enumerate(starts):
    multipliers, result, count = descent(
      args.exponent,
      initial,
      sweeps=args.sweeps,
      candidate_limit=args.candidate_limit,
      coordinate_count=args.coordinate_count,
      rng=rng,
    )
    evaluations += count
    directions = directions_from_multipliers(args.exponent, multipliers)
    row = {
      "start": number,
      "score": list(result),
      "odd_multipliers": list(multipliers),
      "directions": list(directions),
      "evaluations": count,
    }
    row.update(compiled_metrics(args.exponent, directions))
    rows.append(row)
    print(json.dumps(row), flush=True)
  rows.sort(key=lambda row: (row["score"], row["directions"]))
  result = {
    "format": "cryptoqubo.power-two-symbolic-chart-search.v1",
    "exponent": args.exponent,
    "candidate_limit": args.candidate_limit,
    "sweeps": args.sweeps,
    "restarts": args.restarts,
    "coordinate_count": min(args.coordinate_count, args.exponent - 1),
    "evaluations": evaluations,
    "seconds": time.perf_counter() - started,
    "best": rows[0],
    "rows": rows,
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()
