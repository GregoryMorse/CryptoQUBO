#!/usr/bin/env python3
"""Instantiate and exactly test a discovered transducer motif at a new prime."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys
import time

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_dfa_constrained_radix_leaf import (
  qubo_features,
  solve_shared_leaf,
)
from scripts.search_weighted_transducer_leaf import (
  decode_word,
  relation_from_tables,
)


def instantiate_decoder(machine: dict, modulus: int, width: int) -> tuple[int, ...]:
  transitions = tuple(map(int, machine["transitions"]))
  emissions = tuple(map(int, machine["emissions"]))
  terminal = tuple(map(int, machine["terminal"]))
  accepting = set(map(int, machine.get(
    "accepting_states", range(len(transitions) // 2)
  )))
  result = []
  for word in range(1 << width):
    state = 0
    for bit_index in range(width):
      bit = (word >> bit_index) & 1
      state = transitions[2 * state + bit]
    value = decode_word(
      word, width, transitions, emissions, terminal
    ) % modulus
    result.append(value if state in accepting else -1)
  return tuple(result)


def is_additive(table: tuple[int, ...], modulus: int, width: int) -> bool:
  if table[0] < 0 or any(table[1 << bit] < 0 for bit in range(width)):
    return False
  weights = tuple((table[1 << bit] - table[0]) % modulus for bit in range(width))
  return all(
    table[word] >= 0
    and table[word] == sum(
      ((word >> bit) & 1) * weights[bit] for bit in range(width)
    ) % modulus
    for word in range(1 << width)
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--width", type=int, required=True)
  parser.add_argument("--source", type=Path, required=True)
  parser.add_argument("--pair-index", type=int, required=True)
  parser.add_argument("--relaxation-timeout", type=float, default=5.0)
  parser.add_argument("--integer-timeout", type=float, default=60.0)
  parser.add_argument("--seed", type=int, default=20260813)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  source = json.loads(args.source.read_text(encoding="utf-8"))
  record = next(
    row for row in source["records"]
    if int(row["pair_index"]) == args.pair_index
  )
  left = instantiate_decoder(record["left_decoder"], args.modulus, args.width)
  right = instantiate_decoder(record["right_decoder"], args.modulus, args.width)
  required = {
    value for value in range(1, args.modulus)
    if math.gcd(value, args.modulus) == 1
  }
  coverage = [required <= set(left), required <= set(right)]
  relation = relation_from_tables(args.modulus, left, right)
  started = time.monotonic()
  status, coefficients, seconds = "coverage_unsat", None, 0.0
  if relation is not None:
    positive, groups = relation
    total_width = 2 * args.width
    rows = np.arange(1 << total_width, dtype=np.uint64)
    shifts = np.arange(total_width, dtype=np.uint64)
    bits = ((rows[:, None] >> shifts[None, :]) & 1).astype(np.int8)
    features = qubo_features(bits)
    import gurobipy as gp
    env = gp.Env(empty=True)
    env.setParam("OutputFlag", 0)
    env.start()
    try:
      status, coefficients, seconds = solve_shared_leaf(
        env, features, positive, groups,
        args.relaxation_timeout, args.integer_timeout, args.seed,
      )
    finally:
      env.dispose()
  payload = {
    "format": "cryptoqubo.transducer-motif-transfer.v1",
    "source": str(args.source),
    "source_pair_index": args.pair_index,
    "modulus": args.modulus,
    "target": 1,
    "width": args.width,
    "total_leaf_variables": 2 * args.width,
    "auxiliary_bits": 0,
    "coefficient_bound": 2,
    "left_decoder": record["left_decoder"],
    "right_decoder": record["right_decoder"],
    "left_table": left,
    "right_table": right,
    "unit_coverage": coverage,
    "left_additive": is_additive(left, args.modulus, args.width),
    "right_additive": is_additive(right, args.modulus, args.width),
    "status": status,
    "coefficients": list(coefficients or ()),
    "solver_seconds": seconds,
    "elapsed_seconds": time.monotonic() - started,
    "verified": status == "sat",
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "modulus": args.modulus, "pair_index": args.pair_index,
    "coverage": coverage, "status": status,
    "seconds": seconds, "output": str(args.output),
  }))


if __name__ == "__main__":
  main()
