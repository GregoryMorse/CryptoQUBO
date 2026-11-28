#!/usr/bin/env python3
"""Minimize codebook distance subject only to exact quadratic moment trades."""

from __future__ import annotations

import argparse
from itertools import product
import json
from pathlib import Path
import sys
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from pysat.examples.rc2 import RC2
from pysat.formula import IDPool, WCNF

from compiler.trade_qubo import octahedral_trade_hyperedges
from sat_qubo.binary_square import (
  KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS,
  binary_square_auxiliary_columns,
  binary_square_relation_table,
)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("width", type=int, default=6)
  parser.add_argument("--scaffold-width", type=int, default=4)
  parser.add_argument("--free-bits", type=int, default=2)
  parser.add_argument("--seed-supports-json", type=Path, required=True)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  started = perf_counter()
  table = binary_square_relation_table(args.width)
  true_rows = tuple(index for index, value in enumerate(table) if value)
  source_supports = KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS[
    args.scaffold_width
  ]
  low_mask = (1 << args.scaffold_width) - 1
  scaffold_supports = tuple(
    tuple(
      x for x in range(1 << args.width)
      if (x & low_mask) in frozenset(support)
    )
    for support in source_supports
  )
  scaffold = binary_square_auxiliary_columns(
    args.width, scaffold_supports
  )

  seed_payload = json.loads(
    args.seed_supports_json.read_text(encoding="utf-8")
  )
  seed_width = int(seed_payload.get(
    "target_width", seed_payload.get("width", args.width - 1)
  ))
  seed_supports = tuple(
    tuple(map(int, support)) for support in seed_payload["all_supports"]
  )
  raw_free = seed_supports[
    len(source_supports):len(source_supports) + args.free_bits
  ]
  if len(raw_free) != args.free_bits:
    raise ValueError("the seed certificate has too few free supports")
  seed_mask = (1 << seed_width) - 1
  periodic_free = tuple(
    frozenset(
      x for x in range(1 << args.width)
      if (x & seed_mask) in frozenset(support)
    )
    for support in raw_free
  )

  pool = IDPool()

  def bit_variable(group: int, coordinate: int) -> int:
    return pool.id(("bit", group, coordinate))

  formula = WCNF()
  # Translate every free code by the label of x=0.
  for coordinate in range(args.free_bits):
    formula.append([-bit_variable(0, coordinate)])

  trades = octahedral_trade_hyperedges(table, 3 * args.width)
  active_trades = tuple(
    edge for edge in trades
    if all(sum(column[row] for row in edge) % 2 == 0 for column in scaffold)
  )
  trade_clauses = 0
  true_group = {row: group for group, row in enumerate(true_rows)}
  for edge in active_trades:
    variables = tuple(sorted({
      bit_variable(true_group[row], coordinate)
      for row in edge for coordinate in range(args.free_bits)
    }))
    position = {
      variable: index for index, variable in enumerate(variables)
    }
    for assignment in product((0, 1), repeat=len(variables)):
      if any(
        sum(
          assignment[position[bit_variable(true_group[row], coordinate)]]
          for row in edge
        ) & 1
        for coordinate in range(args.free_bits)
      ):
        continue
      formula.append([
        -variable if bit else variable
        for variable, bit in zip(variables, assignment)
      ])
      trade_clauses += 1

  mismatch_variables = []
  for group, original in enumerate(true_rows):
    x = original >> (2 * args.width)
    mismatch = pool.id(("mismatch", group))
    differences = []
    for coordinate in range(args.free_bits):
      variable = bit_variable(group, coordinate)
      seed_bit = int(x in periodic_free[coordinate])
      difference = -variable if seed_bit else variable
      differences.append(difference)
      formula.append([-difference, mismatch])
    formula.append([-mismatch, *differences])
    formula.append([-mismatch], weight=1)
    mismatch_variables.append(mismatch)

  with RC2(formula, adapt=True, exhaust=True, incr=True) as solver:
    model = solver.compute()
    optimum = solver.cost
  if model is None:
    raise RuntimeError("the moment-trade codebook problem is inconsistent")
  positive = {literal for literal in model if literal > 0}
  labels = []
  free_supports = [[] for _ in range(args.free_bits)]
  for group, original in enumerate(true_rows):
    label = 0
    x = original >> (2 * args.width)
    for coordinate in range(args.free_bits):
      bit = int(bit_variable(group, coordinate) in positive)
      label = (label << 1) | bit
      if bit:
        free_supports[coordinate].append(x)
    labels.append(label)
  observed_distance = sum(
    mismatch in positive for mismatch in mismatch_variables
  )
  if observed_distance != optimum:
    raise AssertionError("the MaxSAT cost disagrees with its mismatch model")
  for edge in active_trades:
    groups = tuple(true_group[row] for row in edge)
    if all(
      sum(
        (labels[group] >> (args.free_bits - 1 - coordinate)) & 1
        for group in groups
      ) % 2 == 0
      for coordinate in range(args.free_bits)
    ):
      raise AssertionError("the returned codebook violates a moment trade")

  payload = {
    "relation": "unsigned-binary-square",
    "target_width": args.width,
    "scaffold_width": args.scaffold_width,
    "free_bits": args.free_bits,
    "seed": str(args.seed_supports_json),
    "objective": "minimum changed valid-x labels satisfying all active trades",
    "minimum_seed_distance": optimum,
    "trade_hyperedges": len(trades),
    "active_trade_hyperedges": len(active_trades),
    "trade_clauses": trade_clauses,
    "scaffold_supports": scaffold_supports,
    "free_supports": free_supports,
    "all_supports": [*scaffold_supports, *free_supports],
    "seconds": perf_counter() - started,
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
    print(args.output)


if __name__ == "__main__":
  main()
