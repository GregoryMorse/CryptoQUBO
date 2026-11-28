#!/usr/bin/env python3
"""Construct and exactly project the r=10 residual signature cell.

The selected affine gauge of the tenth-bit obstruction has a three-AND XAG
factorization.  This tool materializes the useful carry/product states, then
exhaustively tests every projection containing the required residual output.
It therefore produces a genuine multi-output technology cell and an exact
minimality statement inside this factorization's state alphabet.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import linprog


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_joint_dyadic_vector_cell import (  # noqa: E402
  exact_cell_separator, verify_cell,
)
from scripts.enumerate_vector_output_q2_cells import feature_row  # noqa: E402


SIGNAL_NAMES = (
  "h01", "v", "h03", "g0", "h05", "g2", "h02", "c4", "residual", "cf",
)


def _states(word: int) -> tuple[int, ...]:
  x0, x1, x2, x3, x4, x5 = ((word >> bit) & 1 for bit in range(6))
  h01 = x0 & x1
  v = x0 ^ x1
  h03 = x0 & x3
  g0 = v & (x0 ^ x3)
  h05 = x0 & x5
  g2 = v & (x0 ^ x5)
  h02 = x0 & x2
  u = x0 ^ x2
  middle_sum = x0 + x4 + g0
  c4 = middle_sum // 2
  g1 = u & (middle_sum & 1)
  final_sum = x0 + g1 + g2
  residual = final_sum & 1
  cf = final_sum // 2
  return h01, v, h03, g0, h05, g2, h02, c4, residual, cf


def _truth_words(states: tuple[tuple[int, ...], ...], subset: tuple[int, ...]):
  return tuple(
    sum(row[index] << output for output, index in enumerate(subset))
    for row in states
  )


def _minimum_linf_separator(
    truth_words: tuple[int, ...], input_count: int, output_count: int,
) -> tuple[tuple[int, ...], float]:
  rows = tuple(itertools.product((0, 1), repeat=input_count + output_count))
  features = np.asarray(tuple(feature_row(row) for row in rows), dtype=float)
  valid = np.asarray([
    sum(row[input_count + bit] << bit for bit in range(output_count))
    == truth_words[sum(row[bit] << bit for bit in range(input_count))]
    for row in rows
  ], dtype=bool)
  dimension = features.shape[1]
  upper = np.vstack((
    np.hstack((-features[~valid], np.zeros(((~valid).sum(), 1)))),
    np.hstack((np.eye(dimension), -np.ones((dimension, 1)))),
    np.hstack((-np.eye(dimension), -np.ones((dimension, 1)))),
  ))
  solved = linprog(
    np.r_[np.zeros(dimension), 1.0],
    A_ub=upper,
    b_ub=np.r_[-np.ones((~valid).sum()), np.zeros(2 * dimension)],
    A_eq=np.hstack((features[valid], np.zeros((valid.sum(), 1)))),
    b_eq=np.zeros(valid.sum()),
    bounds=[(None, None)] * dimension + [(0, None)],
    method="highs",
  )
  if not solved.success:
    raise AssertionError("a known-feasible cell failed coefficient polishing")
  rationals = tuple(
    Fraction(float(value)).limit_denominator(1_000_000)
    for value in solved.x[:dimension]
  )
  denominator = math.lcm(*(value.denominator for value in rationals))
  integers = [
    value.numerator * (denominator // value.denominator)
    for value in rationals
  ]
  divisor = math.gcd(*integers)
  if divisor:
    integers = [value // divisor for value in integers]
  result = tuple(integers)
  verify_cell(truth_words, result, input_count, output_count)
  return result, float(solved.fun)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("target", type=Path)
  parser.add_argument("--gauge-index", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  source = json.loads(args.target.read_text(encoding="utf-8"))
  gauge = source["first_support_gauge_truth_candidates"][args.gauge_index]
  target = tuple((int(gauge["truth_code"]) >> word) & 1 for word in range(64))
  states = tuple(_states(word) for word in range(64))
  if tuple(row[8] for row in states) != target:
    raise AssertionError("the factorization does not match the selected residual gauge")

  started = time.monotonic()
  census = []
  hits = []
  for output_count in range(1, len(SIGNAL_NAMES) + 1):
    tested = feasible = 0
    for subset in itertools.combinations(range(len(SIGNAL_NAMES)), output_count):
      if 8 not in subset:
        continue
      tested += 1
      words = _truth_words(states, subset)
      coefficients = exact_cell_separator(words, 6, output_count)
      if coefficients is None:
        continue
      verify_cell(words, coefficients, 6, output_count)
      feasible += 1
      hits.append({
        "output_indices": list(subset),
        "output_names": [SIGNAL_NAMES[index] for index in subset],
        "truth_words": list(words),
        "coefficients": list(coefficients),
        "coefficient_order": "constant, linears(inputs then outputs), pairs(i<j)",
        "max_abs_coefficient": max(map(abs, coefficients)),
        "nnz": sum(value != 0 for value in coefficients),
      })
    census.append({
      "output_count": output_count, "tested": tested, "feasible": feasible,
    })

  minimum = min((len(hit["output_names"]) for hit in hits), default=None)
  for hit in hits:
    if len(hit["output_names"]) != minimum:
      continue
    polished, relaxation_bound = _minimum_linf_separator(
      tuple(hit["truth_words"]), 6, minimum,
    )
    hit["minimum_linf_coefficients"] = list(polished)
    hit["minimum_linf_relaxation_bound"] = relaxation_bound
    hit["minimum_integer_max_abs_coefficient"] = max(map(abs, polished))
    hit["minimum_linf_nnz"] = sum(value != 0 for value in polished)
    hit["minimum_linf_is_integer_optimal"] = (
      abs(relaxation_bound - max(map(abs, polished))) < 1e-8
    )
  record = {
    "format": "cryptoqubo.dyadic-residual-signature-cell.v1",
    "source": str(args.target),
    "gauge_index": args.gauge_index,
    "gauge": gauge,
    "input_names": [f"x{index}" for index in range(6)],
    "factorization": [
      "u=x0 XOR x2", "v=x0 XOR x1",
      "g0=v AND (x0 XOR x3)",
      "g1=u AND (x0 XOR x4 XOR g0)",
      "g2=v AND (x0 XOR x5)",
      "residual=x0 XOR g1 XOR g2",
    ],
    "candidate_signal_names": list(SIGNAL_NAMES),
    "factorization_verified_all_64_inputs": True,
    "projection_census": census,
    "minimum_output_count_in_candidate_alphabet": minimum,
    "minimum_hits": [hit for hit in hits if len(hit["output_names"]) == minimum],
    "all_hit_count": len(hits),
    "elapsed_seconds": time.monotonic() - started,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "minimum_output_count": minimum,
    "minimum_hit_count": len(record["minimum_hits"]),
    "elapsed_seconds": record["elapsed_seconds"],
  }, indent=2))


if __name__ == "__main__":
  main()
