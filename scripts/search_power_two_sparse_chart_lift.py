#!/usr/bin/env python3
"""Search nested Hensel lifts of sparse affine inverse charts.

If ``d_i`` is a direction modulo ``2**r``, its two valuation-preserving lifts
modulo ``2**(r+1)`` are ``d_i`` and ``d_i + 2**r``.  Appending the new top
direction ``2**r`` gives a complete affine chart at the next width while
preserving the entire parent chart modulo ``2**r``.  Earlier scaling rows
always selected the zero lift bit.  This script searches those lift bits.

The primary objective is the exact number of semantic coordinates after the
proved majority substitutions.  If the optimized increment is uniformly
bounded, the existing coefficient-two DAG router immediately supplies the
desired O(r)-variable, O(r)-nonzero, maxQ-two QUBO family.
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

from sat_qubo.modular_qubo import (
  _majority_optimized_inverse_dag_spec,
  _sparse_2adic_inverse_dag_spec,
)
from scripts.search_power_two_inverse_charts import KNOWN_CHARTS, compiled_metrics


def score(exponent: int, directions: tuple[int, ...]) -> tuple[int, int, int]:
  singletons, monomials, majorities = _majority_optimized_inverse_dag_spec(
    exponent, directions
  )
  return (
    1 + len(singletons) + len(monomials) + len(majorities),
    len(monomials),
    sum(len(bits) for bits, _weight in monomials),
  )


def raw_support(exponent: int, directions: tuple[int, ...]) -> int:
  singletons, monomials = _sparse_2adic_inverse_dag_spec(
    exponent, directions
  )
  return 1 + len(singletons) + len(monomials)


def lift(
    parent: tuple[int, ...], exponent: int, mask: int
) -> tuple[int, ...]:
  """Lift a chart modulo 2**(exponent-1) to modulo 2**exponent."""
  high = 1 << (exponent - 1)
  return tuple(
    direction + (high if mask & (1 << index) else 0)
    for index, direction in enumerate(parent)
  ) + (high,)


def descent(
    exponent: int,
    parent: tuple[int, ...],
    initial_mask: int,
    *,
    sweeps: int,
    rng: random.Random,
) -> tuple[int, tuple[int, ...], tuple[int, int, int], int]:
  width = len(parent)
  mask = initial_mask & ((1 << width) - 1)
  directions = lift(parent, exponent, mask)
  best = score(exponent, directions)
  evaluations = 1
  for _sweep in range(sweeps):
    improved = False
    order = list(range(width))
    rng.shuffle(order)
    for index in order:
      candidate_mask = mask ^ (1 << index)
      candidate_directions = lift(parent, exponent, candidate_mask)
      candidate = score(exponent, candidate_directions)
      evaluations += 1
      if candidate < best:
        mask = candidate_mask
        directions = candidate_directions
        best = candidate
        improved = True
    if not improved:
      break
  return mask, directions, best, evaluations


def parent_key(directions: tuple[int, ...]) -> tuple[int, ...]:
  return directions


def search_level(
    exponent: int,
    parents: list[tuple[int, ...]],
    *,
    beam_width: int,
    random_starts: int,
    sweeps: int,
    rng: random.Random,
) -> tuple[list[tuple[int, ...]], list[dict[str, object]], int]:
  retained: dict[tuple[int, ...], tuple[int, int, int]] = {}
  provenance: dict[tuple[int, ...], dict[str, object]] = {}
  evaluations = 0
  for parent_number, parent in enumerate(parents):
    starts = [0, (1 << len(parent)) - 1]
    starts.extend(
      rng.getrandbits(len(parent)) for _ in range(random_starts)
    )
    for start_number, initial_mask in enumerate(starts):
      mask, directions, result, count = descent(
        exponent,
        parent,
        initial_mask,
        sweeps=sweeps,
        rng=rng,
      )
      evaluations += count
      if directions not in retained or result < retained[directions]:
        retained[directions] = result
        provenance[directions] = {
          "parent_number": parent_number,
          "start_number": start_number,
          "lift_mask": mask,
        }
  ranked = sorted(retained, key=lambda item: (retained[item], item))
  selected = ranked[:beam_width]
  rows = []
  for directions in selected:
    row = {
      **provenance[directions],
      "score": list(retained[directions]),
      "directions": list(directions),
      "raw_support": raw_support(exponent, directions),
    }
    row.update(compiled_metrics(exponent, directions))
    rows.append(row)
  return selected, rows, evaluations


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--initial-exponent", type=int, default=13)
  parser.add_argument("--maximum-exponent", type=int, default=20)
  parser.add_argument("--beam-width", type=int, default=4)
  parser.add_argument("--random-starts", type=int, default=4)
  parser.add_argument("--sweeps", type=int, default=3)
  parser.add_argument("--seed", type=int, default=20260806)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.initial_exponent not in KNOWN_CHARTS:
    parser.error("initial exponent must have a chart in KNOWN_CHARTS")
  if args.maximum_exponent < args.initial_exponent:
    parser.error("maximum exponent is below the initial exponent")
  rng = random.Random(args.seed)
  initial = tuple(KNOWN_CHARTS[args.initial_exponent])
  parents = [initial]
  started = time.perf_counter()
  levels = [{
    "exponent": args.initial_exponent,
    "beam": [{
      "directions": list(initial),
      "score": list(score(args.initial_exponent, initial)),
      "raw_support": raw_support(args.initial_exponent, initial),
      **compiled_metrics(args.initial_exponent, initial),
    }],
    "evaluations": 1,
  }]
  total_evaluations = 1
  for exponent in range(
      args.initial_exponent + 1, args.maximum_exponent + 1
  ):
    parents, rows, evaluations = search_level(
      exponent,
      parents,
      beam_width=args.beam_width,
      random_starts=args.random_starts,
      sweeps=args.sweeps,
      rng=rng,
    )
    total_evaluations += evaluations
    levels.append({
      "exponent": exponent,
      "beam": rows,
      "evaluations": evaluations,
    })
    print(json.dumps({
      "exponent": exponent,
      "best": rows[0],
      "evaluations": evaluations,
    }), flush=True)
  result = {
    "format": "cryptoqubo.power-two-sparse-chart-lift.v1",
    "interpretation": (
      "nested exact Hensel chart lifts; bounded support increments would "
      "prove a linear coefficient-two sparse QUBO family"
    ),
    "seed": args.seed,
    "beam_width": args.beam_width,
    "random_starts": args.random_starts,
    "sweeps": args.sweeps,
    "evaluations": total_evaluations,
    "seconds": time.perf_counter() - started,
    "levels": levels,
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()
