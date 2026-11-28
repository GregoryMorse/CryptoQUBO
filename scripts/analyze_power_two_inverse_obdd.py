#!/usr/bin/env python3
"""Search non-online OBDD orders for compact dyadic inverse constraints.

The online recurrence audit fixes the order a_i -> output_i.  A local
constraint system need not use that order.  This script builds the exact
reduced ordered binary decision diagram of the inverse-pair relation under
interleaved, reversed, bit-reversed, blocked, and locally searched pair
orders.  A bounded-width OBDD has a direct O(number of nodes) local-state
QUBO compilation with bounded coefficients and sparsity.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import random

from search_power_two_dual_chart_transducers import DualChartProfiler


Token = tuple[str, int]


def ordered_word(a: int, b: int, order: tuple[Token, ...]) -> int:
  result = 0
  for depth, (side, index) in enumerate(order):
    source = a if side == "a" else b
    result |= ((source >> index) & 1) << depth
  return result


def obdd_profile(mapping: list[int], order: tuple[Token, ...]) -> dict[str, object]:
  variable_count = len(order)
  current = {
    ordered_word(a, b, order): 1 for a, b in enumerate(mapping)
  }
  widths_reversed = []
  node_counts_reversed = []
  for level in range(variable_count - 1, -1, -1):
    prefixes = {word & ((1 << level) - 1) for word in current}
    signatures: dict[tuple[int, int], int] = {}
    following: dict[int, int] = {}
    for prefix in prefixes:
      low = current.get(prefix, 0)
      high = current.get(prefix | (1 << level), 0)
      signature = (low, high)
      # A node with identical children is eliminated by OBDD reduction.
      if low == high:
        following[prefix] = low
      else:
        following[prefix] = signatures.setdefault(
          signature, len(signatures) + 2
        )
    widths_reversed.append(len(signatures))
    node_counts_reversed.append(len(signatures))
    current = following
  widths = tuple(reversed(widths_reversed))
  return {
    "order": [[side, index] for side, index in order],
    "nodes": sum(node_counts_reversed),
    "maximum_width": max(widths, default=0),
    "width_by_depth": list(widths),
  }


def bit_reverse_order(width: int) -> tuple[int, ...]:
  bits = max(1, (width - 1).bit_length())
  return tuple(sorted(
    range(width),
    key=lambda value: int(f"{value:0{bits}b}"[::-1], 2),
  ))


def paired_order(
    indices: tuple[int, ...], orientations: tuple[int, ...] | None = None
) -> tuple[Token, ...]:
  if orientations is None:
    orientations = (0,) * len(indices)
  result = []
  for index, orientation in zip(indices, orientations):
    pair = (("a", index), ("b", index))
    if orientation:
      pair = tuple(reversed(pair))
    result.extend(pair)
  return tuple(result)


def baseline_orders(width: int) -> dict[str, tuple[Token, ...]]:
  ascending = tuple(range(width))
  descending = tuple(reversed(ascending))
  bit_reversed = bit_reverse_order(width)
  return {
    "paired_lsb": paired_order(ascending),
    "paired_msb": paired_order(descending),
    "paired_bit_reverse": paired_order(bit_reversed),
    "all_a_then_b_lsb": tuple(
      [("a", index) for index in ascending]
      + [("b", index) for index in ascending]
    ),
    "all_a_then_b_msb": tuple(
      [("a", index) for index in descending]
      + [("b", index) for index in descending]
    ),
  }


def search_pair_order(
    mapping: list[int],
    width: int,
    *,
    iterations: int,
    starts: int,
    rng: random.Random,
) -> dict[str, object]:
  best_record = None
  evaluations = 0
  for start in range(starts):
    indices = list(range(width))
    orientations = [0] * width
    if start:
      rng.shuffle(indices)
      orientations = [rng.randrange(2) for _ in range(width)]
    current = obdd_profile(
      mapping, paired_order(tuple(indices), tuple(orientations))
    )
    evaluations += 1
    for _iteration in range(iterations):
      trial_indices = list(indices)
      trial_orientations = list(orientations)
      if rng.random() < 0.75:
        first, second = rng.sample(range(width), 2)
        trial_indices[first], trial_indices[second] = (
          trial_indices[second], trial_indices[first]
        )
      else:
        position = rng.randrange(width)
        trial_orientations[position] ^= 1
      trial = obdd_profile(
        mapping,
        paired_order(tuple(trial_indices), tuple(trial_orientations)),
      )
      evaluations += 1
      trial_score = (trial["nodes"], trial["maximum_width"])
      current_score = (current["nodes"], current["maximum_width"])
      if trial_score <= current_score:
        indices = trial_indices
        orientations = trial_orientations
        current = trial
      if best_record is None or trial_score < (
          best_record["nodes"], best_record["maximum_width"]
      ):
        best_record = trial
  assert best_record is not None
  return {"evaluations": evaluations, **best_record}


def load_chart(path: Path | None, exponent: int) -> tuple[tuple[int, ...], tuple[int, ...]]:
  if path is None:
    width = exponent - 1
    return (1,) * width, (1,) * width
  payload = json.loads(path.read_text(encoding="utf-8"))
  best = payload["best"]
  if int(best["exponent"]) != exponent:
    raise ValueError("dual-chart artifact has the wrong exponent")
  return (
    tuple(int(value) for value in best["left_odd_multipliers"]),
    tuple(int(value) for value in best["right_odd_multipliers"]),
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("exponent", type=int)
  parser.add_argument("--dual-chart", type=Path)
  parser.add_argument("--iterations", type=int, default=1000)
  parser.add_argument("--starts", type=int, default=8)
  parser.add_argument("--seed", type=int, default=1)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  profiler = DualChartProfiler(args.exponent)
  left, right = load_chart(args.dual_chart, args.exponent)
  mapping = [int(value) for value in profiler.mapping(left, right)]
  baselines = {
    name: obdd_profile(mapping, order)
    for name, order in baseline_orders(profiler.width).items()
  }
  searched = search_pair_order(
    mapping,
    profiler.width,
    iterations=args.iterations,
    starts=args.starts,
    rng=random.Random(args.seed),
  )
  result = {
    "exponent": args.exponent,
    "chart": "binary" if args.dual_chart is None else str(args.dual_chart),
    "interpretation": (
      "a uniformly O(r)-node bounded-width family would compile to a sparse "
      "bounded-coefficient linear-size local-constraint QUBO"
    ),
    "baselines": baselines,
    "searched_pair_order": searched,
  }
  rendered = json.dumps(result, indent=2) + "\n"
  print(rendered, end="")
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()
