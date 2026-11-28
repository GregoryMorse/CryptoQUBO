#!/usr/bin/env python3
"""Search direct ``modinv_gf2_8`` lifts with SAT and exact Gaussian algebra."""

from __future__ import annotations

import argparse
from itertools import product
import json
from pathlib import Path
from random import Random

from compiler.gaussian_qubo import synthesize_gaussian_witness_qubo
from compiler.gf2_inversion_qubo import make_gf2_inversion_relation
from compiler.trade_qubo import (
  find_trade_syndrome_coloring,
  octahedral_trade_hyperedges,
)


def _distributed_trade_seed(
    table: tuple[bool, ...],
    width: int,
    random_seed: int,
) -> tuple[int, ...]:
  """Randomly color true rows, then repair every zero-syndrome trade."""

  random = Random(random_seed)
  true_rows = tuple(index for index, value in enumerate(table) if value)
  edges = octahedral_trade_hyperedges(table, 16)
  colors = {
    row: (0 if index == 0 else random.randrange(1 << width))
    for index, row in enumerate(true_rows)
  }
  incident = {row: [] for row in true_rows}
  for edge_index, edge in enumerate(edges):
    for row in edge:
      incident[row].append(edge_index)

  def syndrome(edge):
    value = 0
    for row in edge:
      value ^= colors[row]
    return value

  bad = {index for index, edge in enumerate(edges) if not syndrome(edge)}
  for _iteration in range(10_000):
    if not bad:
      break
    edge_index = random.choice(tuple(bad))
    edge = edges[edge_index]
    choices = []
    for row in edge:
      if row == true_rows[0]:
        continue
      original = colors[row]
      for replacement in range(1 << width):
        if replacement == original:
          continue
        affected = set(incident[row])
        resulting_bad = sum(
          not (
            syndrome(edges[index])
            ^ original
            ^ replacement
          )
          for index in affected
        )
        choices.append((resulting_bad, random.random(), row, replacement))
    _score, _tie, row, replacement = min(choices)
    affected = set(incident[row])
    colors[row] = replacement
    for index in affected:
      if syndrome(edges[index]):
        bad.discard(index)
      else:
        bad.add(index)
  if bad:
    raise RuntimeError("distributed trade-color repair did not converge")
  result = [-1] * len(table)
  for row, color in colors.items():
    result[row] = color
  return tuple(result)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--auxiliaries", type=int, default=1)
  parser.add_argument("--time-limit", type=float, default=240.0)
  parser.add_argument("--maximum-iterations", type=int, default=100)
  parser.add_argument("--basis-clause-batch", type=int, default=32)
  parser.add_argument(
    "--randomize-free-seed",
    type=int,
    metavar="SEED",
    help=(
      "use a one-bit exact trade coloring plus random remaining coordinates"
    ),
  )
  parser.add_argument(
    "--distributed-random-seed",
    type=int,
    metavar="SEED",
    help="randomize all color coordinates and repair zero-syndrome trades",
  )
  parser.add_argument(
    "--output",
    type=Path,
    default=Path(
      "research_results/atom_qubo/modinv-gf2-8-gaussian-m1.json"
    ),
  )
  args = parser.parse_args()

  relation = make_gf2_inversion_relation(8)
  table = tuple(
    relation(*bits) for bits in product((0, 1), repeat=16)
  )
  if (
      args.randomize_free_seed is not None
      and args.distributed_random_seed is not None
  ):
    parser.error("choose only one randomized seed mode")
  seed = None
  trade = None
  if args.distributed_random_seed is not None:
    seed = _distributed_trade_seed(
      table, args.auxiliaries, args.distributed_random_seed
    )
  else:
    trade_width = 1 if args.randomize_free_seed is not None else args.auxiliaries
    trade = find_trade_syndrome_coloring(table, 16, trade_width)
    if trade.status != "sat":
      trade = None
  if args.distributed_random_seed is None and trade is not None:
    seed_values = [0 if color < 0 else color for color in trade.colors]
    if args.randomize_free_seed is not None and args.auxiliaries > 1:
      random = Random(args.randomize_free_seed)
      first_true = next(index for index, value in enumerate(table) if value)
      for index, is_true in enumerate(table):
        if not is_true or index == first_true:
          continue
        seed_values[index] |= random.randrange(
          1 << (args.auxiliaries - 1)
        ) << 1
    seed = tuple(seed_values)

  def progress(stage: str, statistics: dict[str, int | float | str]) -> None:
    print(stage, json.dumps(statistics, sort_keys=True), flush=True)

  result = synthesize_gaussian_witness_qubo(
    relation,
    16,
    args.auxiliaries,
    time_limit=args.time_limit,
    maximum_iterations=args.maximum_iterations,
    basis_clause_batch=args.basis_clause_batch,
    seed_auxiliary_colors=seed,
    force_seed_first=args.distributed_random_seed is not None,
    progress=progress,
  )
  payload = {
    "relation": "modinv_gf2_8",
    "method": "rank-D-1 Gaussian witness SAT",
    "status": result.status,
    "message": result.message,
    "iterations": result.iterations,
    "rank": result.rank,
    "rank_clauses": result.rank_clauses,
    "sign_clauses": result.sign_clauses,
    "growth_clauses": result.growth_clauses,
    "randomize_free_seed": args.randomize_free_seed,
    "distributed_random_seed": args.distributed_random_seed,
    "coefficients": (
      list(result.coefficients) if result.coefficients else None
    ),
    "auxiliary_truth_columns": [
      list(column) for column in result.auxiliary_truth_columns
    ],
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n")
  print(json.dumps({
    key: payload[key] for key in (
      "status", "iterations", "rank", "rank_clauses",
      "sign_clauses", "growth_clauses",
    )
  }, sort_keys=True))


if __name__ == "__main__":
  main()
