#!/usr/bin/env python3
"""Rank non-tight multiplication radices against retained CEGAR conflicts.

Representation count is only a first-order proxy: a QUBO can distinguish
representatives through Boolean features of degree at most two.  This tool
therefore scores every candidate semantic fiber by both its number of raw
representatives and the variance of its linear/quadratic spin features.  The
semantic fibers occurring most often in an exact CEGAR conflict checkpoint
receive the greatest weight.

The result is a search heuristic, not an infeasibility or feasibility proof.
Exact CEGAR still decides every shortlisted radix.
"""

from __future__ import annotations

import argparse
from collections import Counter
import heapq
import itertools
import json
import math
from pathlib import Path
import sys
from typing import Sequence

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import gap_free_subset_sum_bases
from sat_qubo.multiplication_qubo import ExistentialRadixMultiplicationProblem
from scripts.scan_modular_square_bases import parse_basis


def radix_moments(
    basis: Sequence[int], maximum: int
) -> tuple[
    tuple[int, ...],
    tuple[tuple[float, ...], ...],
    tuple[tuple[float, ...], ...],
]:
  """Return counts and degree-one/two spin moments for values ``0..maximum``."""
  width = len(basis)
  pairs = tuple(itertools.combinations(range(width), 2))
  counts = [0] * (maximum + 1)
  linear = [[0] * width for _ in counts]
  quadratic = [[0] * len(pairs) for _ in counts]
  for word in range(1 << width):
    bits = tuple((word >> index) & 1 for index in range(width))
    value = sum(weight * bit for weight, bit in zip(basis, bits))
    if value > maximum:
      continue
    spins = tuple(2 * bit - 1 for bit in bits)
    counts[value] += 1
    for index, spin in enumerate(spins):
      linear[value][index] += spin
    for index, (first, second) in enumerate(pairs):
      quadratic[value][index] += spins[first] * spins[second]
  return (
    tuple(counts),
    tuple(tuple(total / counts[value] for total in row)
          for value, row in enumerate(linear)),
    tuple(tuple(total / counts[value] for total in row)
          for value, row in enumerate(quadratic)),
  )


def fiber_geometry(
    first,
    second,
    output,
    pair: tuple[int, int],
) -> tuple[int, int, int]:
  """Return ``(variable features, variance trace, representatives)``."""
  x, y = pair
  z = x * y
  components = (first, second, output)
  values = (x, y, z)
  counts = tuple(component[0][value]
                 for component, value in zip(components, values))
  if not all(counts):
    return 0, 0, 0
  linear = tuple(component[1][value]
                 for component, value in zip(components, values))
  means = [mean for row in linear for mean in row]
  means.extend(
    mean for component, value in zip(components, values)
    for mean in component[2][value]
  )
  for left in range(3):
    for right in range(left + 1, 3):
      means.extend(a * b for a in linear[left] for b in linear[right])
  variable = sum(abs(mean) < 1.0 - 1e-12 for mean in means)
  trace = round(sum(1.0 - mean * mean for mean in means) * 1_000_000)
  return variable, trace, math.prod(counts)


def fiber_capacity(first, second, output, pair: tuple[int, int]) -> int:
  """Return the Cartesian-product representative count for one semantic."""
  x, y = pair
  return first[0][x] * second[0][y] * output[0][x * y]


def row_original(row: int, visible: int, auxiliary: int) -> tuple[int, ...]:
  """Decode the visible word from CodebookCegar's lexicographic row id."""
  word = row >> auxiliary
  return tuple((word >> (visible - index - 1)) & 1
               for index in range(visible))


def conflict_incidence(payload: dict) -> Counter[tuple[int, int]]:
  """Map retained exact Farkas clauses to semantic-pair incidence counts."""
  problem = ExistentialRadixMultiplicationProblem(
    int(payload["first_maximum"]),
    int(payload["second_maximum"]),
    tuple(map(int, payload["first_basis"])),
    tuple(map(int, payload["second_basis"])),
    tuple(map(int, payload["output_basis"])),
  )
  auxiliary = int(payload.get("auxiliary_bits", 0))
  incidence: Counter[tuple[int, int]] = Counter()
  for clause in payload.get("clauses", ()):
    semantics = {
      problem.values(row_original(int(row), problem.n, auxiliary))[:2]
      for row in clause
    }
    incidence.update(semantics)
  return incidence


def candidate_bases(
    width: int, minimum_total: int, maximum_total: int
) -> tuple[tuple[int, ...], ...]:
  return tuple(
    basis
    for total in range(minimum_total, maximum_total + 1)
    for basis in gap_free_subset_sum_bases(total, width)
  )


def rank_candidates(
    payload: dict,
    *,
    first_bases: Sequence[tuple[int, ...]],
    second_basis: tuple[int, ...],
    output_bases: Sequence[tuple[int, ...]],
    limit: int,
    prefilter_limit: int,
) -> tuple[dict, ...]:
  """Rank a one-sided radix family, retaining a cheap broad prefilter."""
  first_maximum = int(payload["first_maximum"])
  second_maximum = int(payload["second_maximum"])
  product_maximum = first_maximum * second_maximum
  incidence = conflict_incidence(payload)
  if not incidence:
    incidence.update(
      tuple(map(int, pair))
      for pair in payload.get("active_pairs", ())
    )
  maximum_incidence = max(incidence.values(), default=1)
  critical = tuple(sorted(
    pair for pair, count in incidence.items() if count == maximum_incidence
  ))
  focus = tuple(sorted(incidence))
  second = radix_moments(second_basis, second_maximum)
  first_moments = {
    basis: radix_moments(basis, first_maximum) for basis in first_bases
  }
  output_moments = {
    basis: radix_moments(basis, product_maximum) for basis in output_bases
  }

  retained: list[tuple[tuple[int, ...], tuple[int, ...], tuple[int, ...]]] = []
  tested = 0
  for first_basis in first_bases:
    first = first_moments[first_basis]
    for output_basis in output_bases:
      output = output_moments[output_basis]
      tested += 1
      critical_capacity = tuple(
        fiber_capacity(first, second, output, pair) for pair in critical
      )
      focus_capacity = tuple(
        (incidence[pair], fiber_capacity(first, second, output, pair))
        for pair in focus
      )
      # Cheap lexicographic filter: protect the weakest repeatedly conflicting
      # fiber first.  Degree-two geometry is deliberately deferred until after
      # this broad count prefilter; evaluating it for every candidate defeats
      # the purpose of a cheap radix screen.
      cheap = (
        min(critical_capacity, default=0),
        sum(critical_capacity),
        sum(weight * capacity for weight, capacity in focus_capacity),
      )
      item = (cheap, first_basis, output_basis)
      if len(retained) < prefilter_limit:
        heapq.heappush(retained, item)
      elif item > retained[0]:
        heapq.heapreplace(retained, item)

  ranked = []
  for _cheap, first_basis, output_basis in retained:
    first = first_moments[first_basis]
    output = output_moments[output_basis]
    critical_geometry = tuple(
      fiber_geometry(first, second, output, pair) for pair in critical
    )
    focus_geometry = tuple(
      (incidence[pair], fiber_geometry(first, second, output, pair))
      for pair in focus
    )
    all_capacity = tuple(
      fiber_capacity(first, second, output, pair)
      for pair in itertools.product(
        range(first_maximum + 1), range(second_maximum + 1)
      )
    )
    invalid_words = (
      (1 << len(first_basis)) - sum(first[0])
      + (1 << len(second_basis)) - sum(second[0])
      + (1 << len(output_basis)) - sum(output[0])
    )
    score = (
      min((item[0] for item in critical_geometry), default=0),
      min((item[1] for item in critical_geometry), default=0),
      min((item[2] for item in critical_geometry), default=0),
      sum(weight * item[0] for weight, item in focus_geometry),
      sum(weight * item[1] for weight, item in focus_geometry),
      sum(weight * item[2] for weight, item in focus_geometry),
      sum(math.log2(capacity) for capacity in all_capacity if capacity),
      -invalid_words,
    )
    ranked.append((score, first_basis, output_basis, critical_geometry))
  ranked.sort(reverse=True)
  return tuple({
    "first_basis": list(first_basis),
    "second_basis": list(second_basis),
    "output_basis": list(output_basis),
    "score": list(score),
    "critical": [
      {
        "pair": list(pair),
        "conflicts": incidence[pair],
        "variable_features": geometry[0],
        "variance_trace_x1e6": geometry[1],
        "representatives": geometry[2],
      }
      for pair, geometry in zip(critical, critical_geometry)
    ],
    "bases_tested": tested,
  } for score, first_basis, output_basis, critical_geometry
    in ranked[:limit])


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("checkpoint", type=Path)
  parser.add_argument("--first-width", type=int, required=True)
  parser.add_argument("--first-total-min", type=int, required=True)
  parser.add_argument("--first-total-max", type=int, required=True)
  parser.add_argument("--second-basis", type=parse_basis)
  parser.add_argument("--output-width", type=int, required=True)
  parser.add_argument("--output-total-min", type=int, required=True)
  parser.add_argument("--output-total-max", type=int, required=True)
  parser.add_argument("--limit", type=int, default=20)
  parser.add_argument("--prefilter-limit", type=int, default=5000)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  payload = json.loads(args.checkpoint.read_text(encoding="utf-8"))
  second_basis = (
    tuple(args.second_basis) if args.second_basis
    else tuple(map(int, payload["second_basis"]))
  )
  first_bases = candidate_bases(
    args.first_width, args.first_total_min, args.first_total_max
  )
  output_bases = candidate_bases(
    args.output_width, args.output_total_min, args.output_total_max
  )
  ranked = rank_candidates(
    payload,
    first_bases=first_bases,
    second_basis=second_basis,
    output_bases=output_bases,
    limit=args.limit,
    prefilter_limit=min(
      args.prefilter_limit, len(first_bases) * len(output_bases)
    ),
  )
  serialized = json.dumps({
    "relation": "multiplication-radix-capacity-ranking",
    "source": str(args.checkpoint),
    "heuristic_only": True,
    "conflict_incidence": [
      {"pair": list(pair), "count": count}
      for pair, count in conflict_incidence(payload).most_common()
    ],
    "candidates": list(ranked),
  }, indent=2) + "\n"
  if args.output is None:
    print(serialized, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(serialized, encoding="utf-8")


if __name__ == "__main__":
  main()
