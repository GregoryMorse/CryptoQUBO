#!/usr/bin/env python3
"""Audit every affine matched-high-bit lift of the verified modulus-256 leaf.

The tested architecture preserves the 128 zero rows of the 256 certificate,
adds one bit to each operand, and lets every old radix weight independently
choose its congruent representative modulo 512.  Only 2^10 distinct parity
charts occur.  A restricted LP on the inherited zero manifold is a necessary
condition for any quadratic lift, so infeasibility is a sound architectural
rejection (but not a rejection of unrelated modulus-512 charts).
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

import numpy as np
from scipy.optimize import linprog


ROOT = Path(__file__).resolve().parents[1]
CATALOG = ROOT / "sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json"


def inherited_rows(source_modulus: int = 256):
  entries = json.loads(CATALOG.read_text(encoding="utf-8"))["entries"]
  entry = next(
    row for row in entries
    if int(row["modulus"]) == source_modulus and int(row["target"]) == 1
  )
  left = tuple(map(int, entry["left_basis"]))
  right = tuple(map(int, entry["right_basis"]))
  rows = []
  errors = []
  for left_word, right_word, _auxiliary in entry["zero_minterms"]:
    bits = (
      tuple((int(left_word) >> index) & 1 for index in range(len(left)))
      + tuple((int(right_word) >> index) & 1 for index in range(len(right)))
    )
    left_sum = sum(weight * bit for weight, bit in zip(left, bits))
    right_sum = sum(
      weight * bit for weight, bit in zip(right, bits[len(left):])
    )
    if (left_sum * right_sum - 1) % source_modulus:
      raise AssertionError(
        f"the source row is not an inverse modulo {source_modulus}"
      )
    rows.append(bits)
    errors.append(((left_sum * right_sum - 1) // source_modulus) & 1)
  return tuple(rows), tuple(errors)


def affine_span_masks(rows) -> tuple[int, ...]:
  span = {0}
  for coordinate in range(len(rows[0])):
    column = sum(row[coordinate] << index for index, row in enumerate(rows))
    span |= {mask ^ column for mask in tuple(span)}
  return tuple(sorted(span))


def feature_row(values) -> np.ndarray:
  return np.asarray((
    *values,
    *(values[first] * values[second]
      for first in range(len(values))
      for second in range(first + 1, len(values))),
    1,
  ), dtype=float)


def scan(bound: int | None, source_modulus: int = 256) -> dict:
  rows, errors = inherited_rows(source_modulus)
  spans = affine_span_masks(rows)
  base_error = sum(value << index for index, value in enumerate(errors))
  states = ((0, 0), (0, 1), (1, 0), (1, 1))
  features = np.asarray([
    [feature_row((*row, *state)) for state in states] for row in rows
  ])
  coefficient_count = features.shape[-1]
  started = time.monotonic()
  feasible = []
  for lift_mask in spans:
    parity = base_error ^ lift_mask
    equalities = []
    inequalities = []
    for row_index in range(len(rows)):
      desired = (parity >> row_index) & 1
      for state_index, (left_high, right_high) in enumerate(states):
        vector = features[row_index, state_index]
        if left_high ^ right_high == desired:
          equalities.append(vector)
        else:
          inequalities.append(-vector)
    result = linprog(
      np.zeros(coefficient_count),
      A_ub=np.asarray(inequalities),
      b_ub=-np.ones(len(inequalities)),
      A_eq=np.asarray(equalities),
      b_eq=np.zeros(len(equalities)),
      bounds=[((-bound, bound) if bound is not None else (None, None))]
      * coefficient_count,
      method="highs",
    )
    if result.success:
      feasible.append(int(lift_mask))
  return {
    "coefficient_bound": bound,
    "distinct_affine_lift_charts": len(spans),
    "restricted_lp_feasible": len(feasible),
    "feasible_lift_masks": feasible,
    "elapsed_seconds": time.monotonic() - started,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--source-modulus", type=int, default=256)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if args.source_modulus <= 0 or args.source_modulus & (
      args.source_modulus - 1
  ):
    parser.error("source-modulus must be a power of two")
  payload = {
    "format": "cryptoqubo.dyadic512-matched-pair-lift-audit.v1",
    "source_modulus": args.source_modulus,
    "target_modulus": 2 * args.source_modulus,
    "scope": (
      "necessary restricted-LP test for affine congruent lifts of the "
      f"verified modulus-{args.source_modulus} zero chart plus one matched "
      "high bit per side"
    ),
    "bounded_two": scan(2, args.source_modulus),
    "unbounded": scan(None, args.source_modulus),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
