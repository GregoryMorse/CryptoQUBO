#!/usr/bin/env python3
"""Learn a logarithmic-size local state for one diagonal multiplier column."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import random
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.alternating_relation_exposure_qubo import (
  search_alternating_relation_qubo,
)
from compiler.diagonal_multiplication_qubo import (
  DiagonalMultiplicationTransition,
)


def diagonal_transition_seed(
  relation: DiagonalMultiplicationTransition,
  auxiliary_count: int,
  kind: str,
  seed: int,
) -> tuple[tuple[int, ...], ...]:
  """Return structured truth columns for a local learned-state search."""

  if auxiliary_count <= 0:
    raise ValueError("auxiliary_count must be positive")
  supported = {"products", "sum-bits", "thresholds", "carry-xor"}
  if kind not in supported:
    raise ValueError(f"unknown seed kind {kind!r}")
  generator = random.Random(seed)
  order = list(range(relation.term_count))
  generator.shuffle(order)
  columns = [[] for _ in range(auxiliary_count)]
  for row in range(1 << relation.n):
    values = tuple(
      (row >> (relation.n - 1 - bit)) & 1
      for bit in range(relation.n)
    )
    first, second, _output, carry_in, carry_out = relation.split(values)
    products = tuple(a * b for a, b in zip(first, second))
    total = sum(products)
    high_carry = int(
      carry_out == relation.term_count - 1
      and carry_in == relation.term_count - 1
    )
    for coordinate in range(auxiliary_count):
      if kind == "products":
        value = products[order[coordinate % len(order)]]
      elif kind == "sum-bits":
        width = relation.term_count.bit_length()
        value = (total >> (coordinate % width)) & 1
      elif kind == "thresholds":
        threshold = 1 + coordinate % relation.term_count
        value = int(total >= threshold)
      else:
        value = products[order[coordinate % len(order)]] ^ high_carry
      columns[coordinate].append(value)
  return tuple(tuple(column) for column in columns)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("term_count", type=int)
  parser.add_argument("auxiliaries", type=int)
  parser.add_argument(
    "--seed-kind",
    choices=("products", "sum-bits", "thresholds", "carry-xor"),
    default="products",
  )
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--time-limit", type=float, default=900)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  relation = DiagonalMultiplicationTransition(args.term_count)

  result = search_alternating_relation_qubo(
    relation,
    relation.n,
    args.auxiliaries,
    initial_auxiliary_truth_columns=diagonal_transition_seed(
      relation, args.auxiliaries, args.seed_kind, args.seed
    ),
    time_limit=args.time_limit,
    maximum_iterations=300,
    initial_rows=8192,
    separation_batch_size=8192,
    separation_rounds_per_iteration=4,
    perturb_groups=16,
    top_k=min(8, 1 << args.auxiliaries),
    seed=args.seed,
    stable_separation=True,
    progress=lambda event: print(json.dumps(event), flush=True),
  )
  payload = {
    "format": "cryptoqubo.diagonal-multiplication-transition-search.v1",
    "term_count": relation.term_count,
    "carry_bits": relation.carry_bits,
    "semantic_variables": relation.n,
    "local_auxiliaries": args.auxiliaries,
    "seed_kind": args.seed_kind,
    "seed": args.seed,
    "result": asdict(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(args.output)


if __name__ == "__main__":
  main()
