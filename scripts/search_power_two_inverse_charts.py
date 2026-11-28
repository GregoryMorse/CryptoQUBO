#!/usr/bin/env python3
"""Search minimal and expanded 2-adic charts for sparse inverse support.

Every chart has the form

    x(a) = 1 + sum(d[i] * a[i])  (mod 2**r),

The default family has distinct 2-adic valuations ``1, ..., r-1``.  The
``--arbitrary-directions`` family instead permits every nonzero even weight
at every coordinate and accepts a chart exactly when its subset sums cover
all even residues.  Extra directions may therefore be genuinely redundant,
not merely dyadic routing clones.  The search uses complete coordinate
descent within the selected family and does not invoke an ILP/QUBO solver.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
import math
from pathlib import Path
import random
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  _compose_routed_dyadic_inverse_dag_leaf,
  _majority_optimized_inverse_dag_spec,
)


KNOWN_CHARTS = {
  12: (
    2242, 2188, 8, 848, 1312, 2752,
    3200, 2816, 2560, 1024, 2048,
  ),
  13: (
    2566, 2092, 8, 16, 32, 64,
    128, 256, 512, 1024, 2048, 4096,
  ),
}


def known_chart(exponent: int) -> tuple[int, ...] | None:
  if exponent in KNOWN_CHARTS:
    return KNOWN_CHARTS[exponent]
  if exponent > 13:
    return KNOWN_CHARTS[13] + tuple(
      1 << valuation for valuation in range(13, exponent)
    )
  return None


class ChartProfiler:
  """Reusable packed-array profiler for one exponent."""

  def __init__(self, exponent: int, chart_width: int | None = None):
    if exponent < 2 or exponent > 20:
      raise ValueError("require 2 <= exponent <= 20")
    self.exponent = exponent
    self.modulus = 1 << exponent
    self.free_count = (
      exponent - 1 if chart_width is None else chart_width
    )
    if self.free_count < exponent - 1:
      raise ValueError("chart width cannot be below exponent - 1")
    self.size = 1 << self.free_count
    self.modulus_mask = np.uint64(self.modulus - 1)
    masks = np.arange(self.size, dtype=np.uint64)
    self.bits = tuple(
      ((masks >> np.uint64(bit)) & np.uint64(1))
      for bit in range(self.free_count)
    )
    self.degrees = np.fromiter(
      (mask.bit_count() for mask in range(self.size)),
      dtype=np.uint8,
      count=self.size,
    )
    self.inverse_lookup = np.fromiter(
      (
        pow(odd, -1, self.modulus)
        for odd in range(1, self.modulus, 2)
      ),
      dtype=np.uint64,
      count=self.modulus // 2,
    )

  def coefficients(self, directions: tuple[int, ...]) -> np.ndarray:
    if len(directions) != self.free_count:
      raise ValueError("wrong chart width")
    residues = np.ones(self.size, dtype=np.uint64)
    for bit, direction in enumerate(directions):
      residues += self.bits[bit] * np.uint64(direction)
    residues &= self.modulus_mask
    values = self.inverse_lookup[residues >> np.uint64(1)].copy()
    for bit in range(self.free_count):
      half = 1 << bit
      rows = values.reshape(-1, 2 * half)
      rows[:, half:] -= rows[:, :half]
      rows[:, half:] &= self.modulus_mask
    return values

  def covers_even_residues(self, directions: tuple[int, ...]) -> bool:
    """Return whether ``1 + directions`` covers every odd residue."""
    half_modulus = self.modulus // 2
    reachable = {0}
    for direction in directions:
      if direction <= 0 or direction & 1:
        return False
      reduced = (direction // 2) % half_modulus
      reachable |= {
        (residue + reduced) % half_modulus
        for residue in tuple(reachable)
      }
      if len(reachable) == half_modulus:
        return True
    return len(reachable) == half_modulus

  def score(self, directions: tuple[int, ...]) -> tuple[int, int, int]:
    if not self.covers_even_residues(directions):
      return (1 << 30, 1 << 30, 1 << 30)
    coefficients = self.coefficients(directions)
    support = coefficients != 0
    count = int(np.count_nonzero(support))
    maximum_degree = int(self.degrees[support].max(initial=0))
    degree_mass = int(self.degrees[support].sum())
    return count, maximum_degree, degree_mass

  def majority_score(
      self, directions: tuple[int, ...]
  ) -> tuple[int, int, int, int]:
    if not self.covers_even_residues(directions):
      return (1 << 30, 1 << 30, 1 << 30, 1 << 30)
    singleton_weights, monomials, majorities = (
      _majority_optimized_inverse_dag_spec(
        self.exponent, directions
      )
    )
    raw_support, maximum_degree, degree_mass = self.score(directions)
    semantic_coordinates = (
      1 + len(singleton_weights) + len(monomials) + len(majorities)
    )
    return (
      semantic_coordinates,
      raw_support,
      maximum_degree,
      degree_mass,
    )

  def compiled_score(
      self, directions: tuple[int, ...]
  ) -> tuple[int, int, int, int, int]:
    if not self.covers_even_residues(directions):
      return (1 << 30,) * 5
    metrics = compiled_metrics(self.exponent, directions)
    if not metrics.get("compiled"):
      return (1 << 29,) * 5
    raw_support, _maximum_degree, _degree_mass = self.score(directions)
    return (
      int(metrics["compiled_variables"]),
      int(metrics["nnz"]),
      int(metrics["l1"]),
      int(metrics["majority_semantic_coordinates"]),
      raw_support,
    )

  def describe(self, directions: tuple[int, ...]) -> dict[str, object]:
    coefficients = self.coefficients(directions)
    support = np.flatnonzero(coefficients)
    support_set = set(map(int, support))
    histogram = Counter(int(self.degrees[mask]) for mask in support)
    disconnected = tuple(
      mask for mask in support_set
      if mask.bit_count() >= 2 and not any(
        mask ^ (1 << bit) in support_set
        for bit in range(self.free_count) if mask & (1 << bit)
      )
    )
    return {
      "directions": list(directions),
      "raw_support": len(support),
      "maximum_degree": max(histogram, default=0),
      "degree_mass": sum(
        degree * count for degree, count in histogram.items()
      ),
      "degree_histogram": {
        str(degree): histogram[degree] for degree in sorted(histogram)
      },
      "downward_connected": not disconnected,
      "disconnected_count": len(disconnected),
    }


def random_chart(exponent: int, rng: random.Random) -> tuple[int, ...]:
  return tuple(
    (1 << valuation) * rng.randrange(1, 1 << (exponent - valuation), 2)
    for valuation in range(1, exponent)
  )


def expanded_chart(
    core: tuple[int, ...], exponent: int, extras: int, rng: random.Random
) -> tuple[int, ...]:
  return core + tuple(
    rng.randrange(2, 1 << exponent, 2) for _ in range(extras)
  )


def randomized_covering_chart(
    initial: tuple[int, ...],
    exponent: int,
    rng: random.Random,
    *,
    moves: int = 64,
) -> tuple[int, ...]:
  """Randomize a chart while retaining exact residue coverage."""
  profiler = ChartProfiler(exponent, len(initial))
  directions = list(initial)
  for _move in range(moves):
    bit = rng.randrange(len(directions))
    previous = directions[bit]
    directions[bit] = rng.randrange(2, 1 << exponent, 2)
    if not profiler.covers_even_residues(tuple(directions)):
      directions[bit] = previous
  return tuple(directions)


def coordinate_descent(
    profiler: ChartProfiler,
    initial: tuple[int, ...],
    *,
    sweeps: int,
    rng: random.Random,
    objective: str,
    arbitrary_directions: bool,
) -> tuple[tuple[int, ...], tuple[int, ...], int]:
  directions = list(initial)
  score_chart = {
    "raw": profiler.score,
    "majority": profiler.majority_score,
    "compiled": profiler.compiled_score,
  }[objective]
  best_score = score_chart(tuple(directions))
  evaluations = 1
  for _sweep in range(sweeps):
    improved = False
    coordinate_order = list(range(profiler.free_count))
    rng.shuffle(coordinate_order)
    for bit in coordinate_order:
      if arbitrary_directions:
        candidates = list(range(2, profiler.modulus, 2))
      elif bit < profiler.exponent - 1:
        valuation = bit + 1
        candidates = [
          (1 << valuation) * odd_multiplier
          for odd_multiplier in range(
            1, 1 << (profiler.exponent - valuation), 2
          )
        ]
      else:
        candidates = list(range(2, profiler.modulus, 2))
      rng.shuffle(candidates)
      coordinate_best = directions[bit]
      coordinate_score = best_score
      for candidate in candidates:
        if candidate == directions[bit]:
          continue
        directions[bit] = candidate
        score = score_chart(tuple(directions))
        evaluations += 1
        if score < coordinate_score:
          coordinate_best = candidate
          coordinate_score = score
      directions[bit] = coordinate_best
      if coordinate_score < best_score:
        best_score = coordinate_score
        improved = True
    if not improved:
      break
  return tuple(directions), best_score, evaluations


def anneal_chart(
    profiler: ChartProfiler,
    initial: tuple[int, ...],
    *,
    iterations: int,
    maximum_mutation: int,
    rng: random.Random,
    objective: str,
) -> tuple[tuple[int, ...], tuple[int, ...], int]:
  """Escape single-coordinate plateaus with coverage-preserving mutations."""
  if iterations <= 0:
    score = {
      "raw": profiler.score,
      "majority": profiler.majority_score,
      "compiled": profiler.compiled_score,
    }[objective](initial)
    return initial, score, 1
  score_chart = {
    "raw": profiler.score,
    "majority": profiler.majority_score,
    "compiled": profiler.compiled_score,
  }[objective]
  current = list(initial)
  current_score = score_chart(tuple(current))
  best = tuple(current)
  best_score = current_score
  evaluations = 1
  for iteration in range(iterations):
    candidate = list(current)
    mutation_count = rng.randint(
      2 if maximum_mutation >= 2 else 1,
      min(maximum_mutation, len(candidate)),
    )
    for bit in rng.sample(range(len(candidate)), mutation_count):
      candidate[bit] = rng.randrange(2, profiler.modulus, 2)
    candidate_tuple = tuple(candidate)
    if not profiler.covers_even_residues(candidate_tuple):
      continue
    candidate_score = score_chart(candidate_tuple)
    evaluations += 1
    progress = iteration / max(1, iterations - 1)
    temperature = 3.0 * (0.03 / 3.0) ** progress
    primary_delta = candidate_score[0] - current_score[0]
    accept = candidate_score < current_score
    if not accept and primary_delta <= 0:
      accept = rng.random() < 0.15
    elif not accept:
      accept = rng.random() < math.exp(-primary_delta / temperature)
    if accept:
      current = candidate
      current_score = candidate_score
    if candidate_score < best_score:
      best = candidate_tuple
      best_score = candidate_score
  return best, best_score, evaluations


def compiled_metrics(
    exponent: int, directions: tuple[int, ...]
) -> dict[str, object]:
  singleton_weights, monomials, majorities = (
    _majority_optimized_inverse_dag_spec(exponent, directions)
  )
  result: dict[str, object] = {
    "majority_semantic_coordinates": (
      1 + len(singleton_weights) + len(monomials) + len(majorities)
    ),
    "residual_monomials": len(monomials),
    "majorities": len(majorities),
  }
  try:
    problem, encoding = _compose_routed_dyadic_inverse_dag_leaf(
      exponent,
      1,
      singleton_weights,
      monomials,
      majorities,
      right_directions=directions,
      verify_by_enumeration=False,
    )
  except (AssertionError, ValueError) as error:
    result["compiled"] = False
    result["compiler_error"] = str(error)
    return result
  result.update({
    "compiled": True,
    "compiled_variables": encoding.n,
    "left_variables": len(problem.left_basis),
    "right_variables": len(problem.right_basis),
    "nnz": sum(coefficient != 0 for coefficient in encoding.coefficients),
    "l1": sum(map(abs, encoding.coefficients)),
    "max_q": max(map(abs, encoding.coefficients[:-1]), default=0),
  })
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("exponent", type=int)
  parser.add_argument("--restarts", type=int, default=4)
  parser.add_argument("--sweeps", type=int, default=3)
  parser.add_argument("--seed", type=int, default=20260806)
  parser.add_argument("--anneal-iterations", type=int, default=0)
  parser.add_argument("--maximum-mutation", type=int, default=4)
  parser.add_argument(
    "--extra-directions",
    type=int,
    default=0,
    help="append this many redundant even chart directions",
  )
  parser.add_argument(
    "--skip-standard",
    action="store_true",
    help="start from the known lifted chart and random restarts only",
  )
  parser.add_argument(
    "--objective",
    choices=("compiled", "majority", "raw"),
    default="compiled",
    help="optimize compiled variables or a cheaper support proxy",
  )
  parser.add_argument(
    "--arbitrary-directions",
    action="store_true",
    help="allow every nonzero even weight at every coordinate",
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.extra_directions < 0 or args.extra_directions > 3:
    parser.error("require 0 <= extra-directions <= 3")
  if args.anneal_iterations < 0 or args.maximum_mutation < 1:
    parser.error("anneal iterations must be nonnegative and mutation positive")
  profiler = ChartProfiler(
    args.exponent, args.exponent - 1 + args.extra_directions
  )
  rng = random.Random(args.seed)
  standard = tuple(
    1 << valuation for valuation in range(1, args.exponent)
  )
  starts = []
  if not args.skip_standard:
    starts.append(expanded_chart(
      standard, args.exponent, args.extra_directions, rng
    ))
  known = known_chart(args.exponent)
  if known is not None:
    starts.append(expanded_chart(
      known,
      args.exponent,
      args.extra_directions,
      rng,
    ))
  for _restart in range(args.restarts):
    if args.arbitrary_directions:
      starts.append(randomized_covering_chart(
        expanded_chart(
          standard, args.exponent, args.extra_directions, rng
        ),
        args.exponent,
        rng,
      ))
    else:
      starts.append(expanded_chart(
        random_chart(args.exponent, rng),
        args.exponent,
        args.extra_directions,
        rng,
      ))
  if not starts:
    parser.error("no initial charts: enable standard or request a restart")

  started = time.perf_counter()
  retained: dict[tuple[int, ...], tuple[int, ...]] = {}
  evaluations = 0
  for number, initial in enumerate(starts):
    directions, score, count = coordinate_descent(
      profiler,
      initial,
      sweeps=args.sweeps,
      rng=rng,
      objective=args.objective,
      arbitrary_directions=args.arbitrary_directions,
    )
    if args.anneal_iterations:
      annealed, annealed_score, annealed_count = anneal_chart(
        profiler,
        directions,
        iterations=args.anneal_iterations,
        maximum_mutation=args.maximum_mutation,
        rng=rng,
        objective=args.objective,
      )
      count += annealed_count
      if annealed_score < score:
        directions, score, refinement_count = coordinate_descent(
          profiler,
          annealed,
          sweeps=args.sweeps,
          rng=rng,
          objective=args.objective,
          arbitrary_directions=args.arbitrary_directions,
        )
        count += refinement_count
    evaluations += count
    retained[directions] = score
    print(
      json.dumps({
        "start": number,
        "score": score,
        "directions": directions,
        "evaluations": count,
      }),
      flush=True,
    )

  ranked = sorted(
    retained, key=lambda directions: (retained[directions], directions)
  )
  rows = []
  for directions in ranked:
    row = profiler.describe(directions)
    row.update(compiled_metrics(args.exponent, directions))
    rows.append(row)
  payload = {
    "format": "cryptoqubo.power-two-inverse-chart-search.v1",
    "exponent": args.exponent,
    "seed": args.seed,
    "restarts": args.restarts,
    "extra_directions": args.extra_directions,
    "skip_standard": args.skip_standard,
    "sweeps": args.sweeps,
    "anneal_iterations": args.anneal_iterations,
    "maximum_mutation": args.maximum_mutation,
    "objective": args.objective,
    "arbitrary_directions": args.arbitrary_directions,
    "evaluations": evaluations,
    "elapsed_seconds": time.perf_counter() - started,
    "charts": rows,
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()
