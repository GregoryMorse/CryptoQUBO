#!/usr/bin/env python3
"""Farkas-guided unrestricted codebook search for multiplication graphs."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.multibit_refinement_cegar_qubo import synthesize_multibit_refinement_qubo
from compiler.multiplication_qubo import (
  _THREE_BY_THREE_FOUR_AUX_LABELS,
  make_rectangular_multiplication_relation,
)
from compiler.trade_qubo import octahedral_trade_hyperedges
from scripts.search_mul2x5_run_state_fixed import run_state_values


_TWO_BY_FOUR_LABELS = (
  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  0, 8, 4, 12, 1, 9, 5, 13, 0, 8, 4, 12, 1, 9, 5, 13,
  0, 8, 4, 2, 1, 9, 10, 2, 0, 8, 4, 10, 1, 9, 11, 3,
)

_TWO_BY_THREE_LABELS = (
  0, 0, 0, 0, 0, 0, 0, 0,
  0, 0, 0, 0, 0, 0, 0, 0,
  0, 0, 4, 4, 1, 1, 5, 5,
  2, 0, 4, 2, 3, 1, 2, 2,
)


def seed_columns(
  first_bits: int,
  second_bits: int,
  free_bits: int,
  kind: str,
  drop: int,
) -> tuple[tuple[int, ...], ...]:
  input_count = 2 * (first_bits + second_bits)
  columns = [[0] * (1 << input_count) for _ in range(free_bits)]
  for first in range(1 << first_bits):
    for second in range(1 << second_bits):
      product = first * second
      row = (
        (first << (2 * second_bits + first_bits))
        | (second << (first_bits + second_bits))
        | product
      )
      if kind == "three-by-three-drop":
        label = _THREE_BY_THREE_FOUR_AUX_LABELS[8 * first + second]
        values = tuple((label >> (3 - index)) & 1 for index in range(4))
        values = tuple(value for index, value in enumerate(values) if index != drop)
      elif kind == "two-by-four-drop":
        label = _TWO_BY_FOUR_LABELS[16 * first + second]
        values = tuple((label >> (3 - index)) & 1 for index in range(4))
        values = tuple(value for index, value in enumerate(values) if index != drop)
      elif kind == "two-by-three-drop":
        label = _TWO_BY_THREE_LABELS[8 * first + second]
        values = tuple((label >> (2 - index)) & 1 for index in range(3))
        values = tuple(
          value for index, value in enumerate(values) if index != drop
        )
      elif kind == "two-by-five-patch-or":
        values = run_state_values(first, second, "patch-or")
      elif kind == "two-by-five-drop":
        source = run_state_values(first, second, "patch-or")
        if (first, second) == (3, 27):
          source = (0, *source[1:])
        values = tuple(
          value for index, value in enumerate(source) if index != drop
        )
      else:
        raise ValueError(f"unsupported seed kind {kind!r}")
      if len(values) != free_bits:
        raise ValueError("seed width does not match free-bit count")
      for column, value in zip(columns, values):
        column[row] = value
  return tuple(map(tuple, columns))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--first-bits", type=int, required=True)
  parser.add_argument("--second-bits", type=int, required=True)
  parser.add_argument("--free-bits", type=int, required=True)
  parser.add_argument(
    "--seed-kind",
    choices=(
      "none",
      "three-by-three-drop",
      "two-by-three-drop",
      "two-by-four-drop",
      "two-by-five-patch-or",
      "two-by-five-drop",
    ),
    required=True,
  )
  parser.add_argument("--drop", type=int, default=0)
  parser.add_argument("--maximum-seed-distance", type=int)
  parser.add_argument("--time-limit", type=float, default=900)
  parser.add_argument("--iterations", type=int, default=100000)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  input_count = 2 * (args.first_bits + args.second_bits)
  relation = make_rectangular_multiplication_relation(
    args.first_bits, args.second_bits
  )
  seeds = None
  if args.seed_kind != "none":
    seeds = seed_columns(
      args.first_bits,
      args.second_bits,
      args.free_bits,
      args.seed_kind,
      args.drop,
    )
  elif args.maximum_seed_distance is not None:
    parser.error("--maximum-seed-distance requires a nontrivial seed")
  result = synthesize_multibit_refinement_qubo(
    relation,
    input_count,
    (),
    args.free_bits,
    seed_columns=seeds,
    maximum_seed_distance=args.maximum_seed_distance,
    optimize_seed_distance=seeds is not None,
    trade_hyperedges=octahedral_trade_hyperedges(relation, input_count),
    time_limit=args.time_limit,
    maximum_iterations=args.iterations,
    cut_batch_size=8192,
    minimize_conflicts=True,
    progress=lambda event, data: print(
      json.dumps({"event": event, **data}), flush=True
    ),
  )
  payload = {
    "format": "cryptoqubo.multiplication-multibit-cegar.v1",
    "first_bits": args.first_bits,
    "second_bits": args.second_bits,
    "free_bits": args.free_bits,
    "seed_kind": args.seed_kind,
    "drop": args.drop,
    "maximum_seed_distance": args.maximum_seed_distance,
    **asdict(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({"status": result.status, "message": result.message}))
  print(args.output)


if __name__ == "__main__":
  main()
