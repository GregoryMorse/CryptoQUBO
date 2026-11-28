#!/usr/bin/env python3
"""Search affine 2-adic charts for a small exact residual transducer.

The existing chart search minimizes inverse Mobius support.  This experiment
targets a different sufficient condition for a linear sparse QUBO: after the
constant and singleton inverse interpolation is removed, the remaining state
word should be computable by a bounded-state low-to-high transducer.  A
q-state transducer has a constant-size local transition relation when q is
bounded, so unrolling it gives O(r) variables, O(r) couplers, and a constant
coefficient alphabet.

Charts have one direction of each 2-adic valuation,

    x(a) = 1 + sum(2^(i+1) * u_i * a_i)  (mod 2^r),

with odd multipliers u_i.  Requiring u_0 = 1 (mod 4) preserves the uniform
factor 64 in the nonlinear remainder.  The top three directions are purely
affine and do not affect the r-6 state bits, but are retained in exported
charts so coverage of every odd residue is immediate.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import random

import numpy as np


class RecurrenceChartProfiler:
  def __init__(self, horizon: int):
    if not 1 <= horizon <= 16:
      raise ValueError("require 1 <= horizon <= 16")
    self.horizon = horizon
    self.exponent = horizon + 6
    self.modulus = 1 << self.exponent
    self.modulus_mask = np.uint64(self.modulus - 1)
    # Two fixed low bits followed by one streamed input per state bit.
    self.relevant_width = horizon + 2
    self.size = 1 << self.relevant_width
    words = np.arange(self.size, dtype=np.uint64)
    self.bits = tuple(
      (words >> np.uint64(index)) & np.uint64(1)
      for index in range(self.relevant_width)
    )
    self.inverse_lookup = np.fromiter(
      (pow(odd, -1, self.modulus)
       for odd in range(1, self.modulus, 2)),
      dtype=np.uint64,
      count=self.modulus // 2,
    )

  def full_directions(
      self, odd_multipliers: tuple[int, ...]
  ) -> tuple[int, ...]:
    if len(odd_multipliers) != self.relevant_width:
      raise ValueError("wrong multiplier width")
    directions = tuple(
      ((1 << (index + 1)) * odd_multipliers[index]) % self.modulus
      for index in range(self.relevant_width)
    )
    # The top three input directions cannot affect the nonlinear state.
    return directions + tuple(
      1 << valuation
      for valuation in range(self.relevant_width + 1, self.exponent)
    )

  def state_table(
      self, odd_multipliers: tuple[int, ...]
  ) -> np.ndarray:
    directions = self.full_directions(odd_multipliers)
    if odd_multipliers[0] % 4 != 1:
      raise ValueError("the valuation-one multiplier must be 1 mod 4")
    residues = np.ones(self.size, dtype=np.uint64)
    affine = np.ones(self.size, dtype=np.uint64)
    for index in range(self.relevant_width):
      direction = directions[index]
      residues += self.bits[index] * np.uint64(direction)
      singleton = (
        pow(1 + direction, -1, self.modulus) - 1
      ) % self.modulus
      affine += self.bits[index] * np.uint64(singleton)
    residues &= self.modulus_mask
    affine &= self.modulus_mask
    inverse = self.inverse_lookup[residues >> np.uint64(1)]
    remainder = (inverse - affine) & self.modulus_mask
    if np.any(remainder & np.uint64(63)):
      raise AssertionError("chart lost the uniform nonlinear factor 64")
    return remainder >> np.uint64(6)

  def branch_profile(
      self, state: np.ndarray, branch: int
  ) -> tuple[int, tuple[int, ...]]:
    next_classes = [0] * (1 << self.horizon)
    counts = [1]
    for depth in range(self.horizon - 1, -1, -1):
      signatures: dict[tuple[int, int, int, int], int] = {}
      current_classes = []
      for prefix in range(1 << depth):
        zero_word = branch | (prefix << 2)
        one_word = zero_word | (1 << (depth + 2))
        signature = (
          (int(state[zero_word]) >> depth) & 1,
          next_classes[prefix],
          (int(state[one_word]) >> depth) & 1,
          next_classes[prefix | (1 << depth)],
        )
        current_classes.append(
          signatures.setdefault(signature, len(signatures))
        )
      counts.append(len(signatures))
      next_classes = current_classes
    counts.reverse()
    return max(counts), tuple(counts)

  def describe(
      self, odd_multipliers: tuple[int, ...]
  ) -> dict[str, object]:
    state = self.state_table(odd_multipliers)
    branches = []
    for branch in range(4):
      maximum, profile = self.branch_profile(state, branch)
      branches.append({
        "a0": branch & 1,
        "a1": (branch >> 1) & 1,
        "maximum_residual_classes": maximum,
        "memory_bits": math.ceil(math.log2(maximum)),
        "profile_by_depth": list(profile),
      })
    return {
      "exponent": self.exponent,
      "horizon_state_bits": self.horizon,
      "odd_multipliers": list(odd_multipliers),
      "directions": list(self.full_directions(odd_multipliers)),
      "maximum_residual_classes": max(
        int(branch["maximum_residual_classes"])
        for branch in branches
      ),
      "sum_residual_classes": sum(
        sum(int(value) for value in branch["profile_by_depth"])
        for branch in branches
      ),
      "branches": branches,
    }

  def score(
      self,
      odd_multipliers: tuple[int, ...],
      selected_branch: int | None = None,
  ) -> tuple[int, int]:
    result = self.describe(odd_multipliers)
    branches = result["branches"]
    if selected_branch is not None:
      branches = (branches[selected_branch],)
    return (
      max(int(branch["maximum_residual_classes"]) for branch in branches),
      sum(
        sum(int(value) for value in branch["profile_by_depth"])
        for branch in branches
      ),
    )


def candidate_multipliers(
    profiler: RecurrenceChartProfiler,
    index: int,
    limit: int,
) -> tuple[int, ...]:
  period = 1 << (profiler.exponent - index - 1)
  if index == 0:
    values = range(1, period, 4)
  else:
    values = range(1, period, 2)
  values = tuple(values)
  if len(values) <= 2 * limit:
    return values
  low = values[:limit]
  high = values[-limit:]
  return tuple(dict.fromkeys((*low, *high)))


def coordinate_descent(
    profiler: RecurrenceChartProfiler,
    initial: tuple[int, ...],
    *,
    sweeps: int,
    candidate_limit: int,
    rng: random.Random,
    selected_branch: int | None,
) -> tuple[tuple[int, ...], tuple[int, int], int]:
  current = list(initial)
  best_score = profiler.score(tuple(current), selected_branch)
  evaluations = 1
  for _sweep in range(sweeps):
    improved = False
    order = list(range(profiler.relevant_width))
    rng.shuffle(order)
    for index in order:
      retained = current[index]
      coordinate_score = best_score
      candidates = list(candidate_multipliers(
        profiler, index, candidate_limit
      ))
      rng.shuffle(candidates)
      for candidate in candidates:
        if candidate == retained:
          continue
        current[index] = candidate
        score = profiler.score(tuple(current), selected_branch)
        evaluations += 1
        if score < coordinate_score:
          retained = candidate
          coordinate_score = score
      current[index] = retained
      if coordinate_score < best_score:
        best_score = coordinate_score
        improved = True
    if not improved:
      break
  return tuple(current), best_score, evaluations


def random_start(
    profiler: RecurrenceChartProfiler,
    candidate_limit: int,
    rng: random.Random,
) -> tuple[int, ...]:
  return tuple(
    rng.choice(candidate_multipliers(profiler, index, candidate_limit))
    for index in range(profiler.relevant_width)
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--horizon", type=int, default=8)
  parser.add_argument("--starts", type=int, default=4)
  parser.add_argument("--sweeps", type=int, default=2)
  parser.add_argument("--candidate-limit", type=int, default=12)
  parser.add_argument("--seed", type=int, default=1)
  parser.add_argument("--output", type=Path)
  parser.add_argument(
    "--branch",
    type=int,
    choices=range(4),
    help=(
      "optimize one fixed (a0,a1) branch; four separately solved branches "
      "still form a constant-size factoring reduction"
    ),
  )
  args = parser.parse_args()

  profiler = RecurrenceChartProfiler(args.horizon)
  rng = random.Random(args.seed)
  binary = (1,) * profiler.relevant_width
  records = [{
    "kind": "binary_baseline",
    **profiler.describe(binary),
  }]
  best = binary
  best_score = profiler.score(binary, args.branch)
  total_evaluations = 1
  for start_index in range(args.starts):
    initial = binary if start_index == 0 else random_start(
      profiler, args.candidate_limit, rng
    )
    chart, score, evaluations = coordinate_descent(
      profiler,
      initial,
      sweeps=args.sweeps,
      candidate_limit=args.candidate_limit,
      rng=rng,
      selected_branch=args.branch,
    )
    total_evaluations += evaluations
    records.append({
      "kind": "coordinate_descent",
      "start_index": start_index,
      "evaluations": evaluations,
      **profiler.describe(chart),
    })
    if score < best_score:
      best = chart
      best_score = score
  result = {
    "objective": (
      "lexicographically minimize exact maximum residual classes, then "
      "total residual classes"
    ),
    "selected_branch": args.branch,
    "sufficient_condition": (
      "a uniformly bounded residual-state count gives an O(r)-tile local "
      "transducer QUBO with constant coefficients and sparsity"
    ),
    "evaluations": total_evaluations,
    "best": profiler.describe(best),
    "records": records,
  }
  rendered = json.dumps(result, indent=2) + "\n"
  print(rendered, end="")
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()
