#!/usr/bin/env python3
"""Search paired affine charts that make dyadic inversion locally simple.

For valuation-preserving charts

    L(a) = 1 + sum(2^(i+1) l_i a_i),
    R(b) = 1 + sum(2^(i+1) r_i b_i),

with odd multipliers, both maps biject the Boolean cube with the odd residues
modulo 2**r.  This script minimizes the exact residual-state complexity of
the permutation b = R**-1(L(a)**-1).  Unlike the single-chart state audit,
this permits the asymmetric L != R structure seen in the best catalog leaves.

A uniformly bounded residual-state count is sufficient for a constructable
O(r)-tile, O(r)-sparse, bounded-coefficient QUBO: unroll the finite transducer
and expose its constant-size transition relation at every digit.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import random

import numpy as np


class DualChartProfiler:
  def __init__(self, exponent: int):
    if not 3 <= exponent <= 18:
      raise ValueError("require 3 <= exponent <= 18")
    self.exponent = exponent
    self.width = exponent - 1
    self.modulus = 1 << exponent
    self.mask = np.uint64(self.modulus - 1)
    self.size = 1 << self.width
    words = np.arange(self.size, dtype=np.uint64)
    self.bits = tuple(
      (words >> np.uint64(index)) & np.uint64(1)
      for index in range(self.width)
    )
    self.inverse_lookup = np.fromiter(
      (pow(odd, -1, self.modulus)
       for odd in range(1, self.modulus, 2)),
      dtype=np.uint64,
      count=self.modulus // 2,
    )

  def directions(self, multipliers: tuple[int, ...]) -> tuple[int, ...]:
    if len(multipliers) != self.width:
      raise ValueError("wrong chart width")
    return tuple(
      ((1 << (index + 1)) * multipliers[index]) % self.modulus
      for index in range(self.width)
    )

  def mapping(
      self,
      left: tuple[int, ...],
      right: tuple[int, ...],
  ) -> np.ndarray:
    left_directions = self.directions(left)
    right_directions = self.directions(right)
    residues = np.ones(self.size, dtype=np.uint64)
    for index, direction in enumerate(left_directions):
      residues += self.bits[index] * np.uint64(direction)
    residues &= self.mask
    inverse = self.inverse_lookup[residues >> np.uint64(1)]

    remainder = (inverse - np.uint64(1)) & self.mask
    encoded = np.zeros(self.size, dtype=np.uint64)
    for index, direction in enumerate(right_directions):
      bit = (remainder >> np.uint64(index + 1)) & np.uint64(1)
      encoded |= bit << np.uint64(index)
      remainder = (remainder - bit * np.uint64(direction)) & self.mask
    if np.any(remainder):
      raise AssertionError("right chart failed to encode an odd residue")
    return encoded

  def residual_profile(self, mapping: np.ndarray) -> tuple[int, tuple[int, ...]]:
    next_classes = [0] * self.size
    counts = [1]
    for depth in range(self.width - 1, -1, -1):
      signatures: dict[tuple[int, int, int, int], int] = {}
      current_classes = []
      for prefix in range(1 << depth):
        zero = prefix
        one = prefix | (1 << depth)
        signature = (
          (int(mapping[zero]) >> depth) & 1,
          next_classes[zero],
          (int(mapping[one]) >> depth) & 1,
          next_classes[one],
        )
        current_classes.append(
          signatures.setdefault(signature, len(signatures))
        )
      counts.append(len(signatures))
      next_classes = current_classes
    counts.reverse()
    return max(counts), tuple(counts)

  def describe(
      self,
      left: tuple[int, ...],
      right: tuple[int, ...],
  ) -> dict[str, object]:
    maximum, profile = self.residual_profile(self.mapping(left, right))
    return {
      "exponent": self.exponent,
      "left_odd_multipliers": list(left),
      "right_odd_multipliers": list(right),
      "left_directions": list(self.directions(left)),
      "right_directions": list(self.directions(right)),
      "maximum_residual_classes": maximum,
      "memory_bits": math.ceil(math.log2(maximum)),
      "profile_by_depth": list(profile),
      "sum_residual_classes": sum(profile),
    }

  def score(
      self,
      left: tuple[int, ...],
      right: tuple[int, ...],
  ) -> tuple[int, int]:
    record = self.describe(left, right)
    return (
      int(record["maximum_residual_classes"]),
      int(record["sum_residual_classes"]),
    )

  def conjugate_right(self, left: tuple[int, ...]) -> tuple[int, ...]:
    result = []
    for index, direction in enumerate(self.directions(left)):
      conjugate = (pow(1 + direction, -1, self.modulus) - 1) % self.modulus
      result.append(conjugate >> (index + 1))
    return tuple(result)


def candidates(
    profiler: DualChartProfiler, index: int, limit: int
) -> tuple[int, ...]:
  period = 1 << (profiler.exponent - index - 1)
  values = tuple(range(1, period, 2))
  if len(values) <= 2 * limit:
    return values
  return tuple(dict.fromkeys((*values[:limit], *values[-limit:])))


def coordinate_descent(
    profiler: DualChartProfiler,
    initial_left: tuple[int, ...],
    initial_right: tuple[int, ...],
    *,
    sweeps: int,
    candidate_limit: int,
    rng: random.Random,
) -> tuple[tuple[int, ...], tuple[int, ...], tuple[int, int], int]:
  left = list(initial_left)
  right = list(initial_right)
  best_score = profiler.score(tuple(left), tuple(right))
  evaluations = 1
  for _sweep in range(sweeps):
    improved = False
    coordinates = [
      (side, index)
      for side in (0, 1)
      for index in range(profiler.width)
    ]
    rng.shuffle(coordinates)
    for side, index in coordinates:
      chart = left if side == 0 else right
      retained = chart[index]
      coordinate_score = best_score
      pool = list(candidates(profiler, index, candidate_limit))
      rng.shuffle(pool)
      for candidate in pool:
        if candidate == retained:
          continue
        chart[index] = candidate
        score = profiler.score(tuple(left), tuple(right))
        evaluations += 1
        if score < coordinate_score:
          retained = candidate
          coordinate_score = score
      chart[index] = retained
      if coordinate_score < best_score:
        best_score = coordinate_score
        improved = True
    if not improved:
      break
  return tuple(left), tuple(right), best_score, evaluations


def random_chart(
    profiler: DualChartProfiler, limit: int, rng: random.Random
) -> tuple[int, ...]:
  return tuple(
    rng.choice(candidates(profiler, index, limit))
    for index in range(profiler.width)
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("exponent", type=int)
  parser.add_argument("--starts", type=int, default=8)
  parser.add_argument("--sweeps", type=int, default=3)
  parser.add_argument("--candidate-limit", type=int, default=16)
  parser.add_argument("--seed", type=int, default=1)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  profiler = DualChartProfiler(args.exponent)
  rng = random.Random(args.seed)
  binary = (1,) * profiler.width
  conjugate = profiler.conjugate_right(binary)
  baselines = [
    {"kind": "binary_binary", **profiler.describe(binary, binary)},
    {"kind": "binary_conjugate", **profiler.describe(binary, conjugate)},
  ]
  best_left = binary
  best_right = conjugate
  best_score = profiler.score(best_left, best_right)
  records = []
  evaluations = 2
  for start in range(args.starts):
    if start == 0:
      initial_left, initial_right = binary, conjugate
    elif start == 1:
      initial_left = random_chart(profiler, args.candidate_limit, rng)
      initial_right = profiler.conjugate_right(initial_left)
    else:
      initial_left = random_chart(profiler, args.candidate_limit, rng)
      initial_right = random_chart(profiler, args.candidate_limit, rng)
    left, right, score, count = coordinate_descent(
      profiler,
      initial_left,
      initial_right,
      sweeps=args.sweeps,
      candidate_limit=args.candidate_limit,
      rng=rng,
    )
    evaluations += count
    records.append({
      "kind": "coordinate_descent",
      "start": start,
      "evaluations": count,
      **profiler.describe(left, right),
    })
    if score < best_score:
      best_left, best_right, best_score = left, right, score
  result = {
    "objective": (
      "minimize the exact residual-state count of R^-1 o inversion o L"
    ),
    "sufficient_condition": (
      "bounded states across widths imply a constructable linear sparse "
      "bounded-coefficient local-transition QUBO"
    ),
    "evaluations": evaluations,
    "best": profiler.describe(best_left, best_right),
    "baselines": baselines,
    "records": records,
  }
  rendered = json.dumps(result, indent=2) + "\n"
  print(rendered, end="")
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()
