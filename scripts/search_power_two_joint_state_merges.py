#!/usr/bin/env python3
"""Test arithmetic weight merges in the dyadic inverse state charts.

The exponent-11 chart contains three Boolean coordinates with normalized
weight 16 modulo 32.  Their arithmetic contribution depends only on their
parity, so they may be replaced by one coordinate before quadratization.
Together with the other majority and residual-state coordinates, this gives
an exact eight-coordinate state code -- the information minimum five plus
three exposed-state coordinates.  This script asks whether the complete
seven-input/eight-output graph is the zero set of one nonnegative quadratic.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import itertools
import json
from math import lcm
from pathlib import Path
import time

import numpy as np
from scipy.linalg import null_space
from scipy.optimize import linprog
from scipy.sparse import csr_array


EXPONENT = 11
INPUT_WIDTH = 7
MODULUS = 32
MAJORITIES = (
  ((0, 2, 4), 8),
  ((0, 1, 6), 16),
  ((0, 1, 5), 24),
  ((0, 2, 5), 16),
  ((0, 1, 4), 28),
  ((1, 3, 4), 16),
)
RESIDUAL_COEFFICIENTS = {
  0b0011: 21,
  0b0101: 19,
  0b0110: 15,
  0b0111: 18,
  0b1001: 26,
  0b1010: 22,
  0b1011: 4,
  0b1100: 20,
  0b1101: 8,
  0b1110: 16,
}
STATE_WORDS = {
  0: (0, 0, 0, 0),
  9: (1, 1, 1, 1),
  15: (0, 0, 1, 0),
  19: (0, 1, 1, 0),
  20: (1, 1, 1, 0),
  21: (0, 0, 0, 1),
  22: (1, 0, 0, 1),
  26: (1, 1, 0, 1),
}
STATE_WEIGHTS = (1, 4, 15, 21)
OUTPUT_WEIGHTS = (8, 16, 24, 28, *STATE_WEIGHTS)
OUTPUT_WIDTH = len(OUTPUT_WEIGHTS)
VARIABLES = INPUT_WIDTH + OUTPUT_WIDTH


def state_code(inputs: tuple[int, ...]) -> tuple[int, ...]:
  majorities = tuple(
    int(sum(inputs[index] for index in indices) >= 2)
    for indices, _weight in MAJORITIES
  )
  merged_weight_16 = majorities[1] ^ majorities[3] ^ majorities[5]
  low = sum(inputs[index] << index for index in range(4))
  residual = sum(
    weight for mask, weight in RESIDUAL_COEFFICIENTS.items()
    if low & mask == mask
  ) % MODULUS
  state = STATE_WORDS[residual]
  outputs = (
    majorities[0], merged_weight_16, majorities[2], majorities[4], *state
  )
  before = sum(
    value * weight
    for value, (_indices, weight) in zip(majorities, MAJORITIES)
  ) + sum(value * weight for value, weight in zip(state, STATE_WEIGHTS))
  after = sum(value * weight for value, weight in zip(outputs, OUTPUT_WEIGHTS))
  if before % MODULUS != after % MODULUS:
    raise AssertionError("equal-weight merge changed the arithmetic state")
  return outputs


def features(bits: tuple[int, ...]) -> tuple[int, ...]:
  return (
    *bits,
    *(bits[first] * bits[second]
      for first in range(VARIABLES)
      for second in range(first + 1, VARIABLES)),
    1,
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  started = time.perf_counter()
  rows = tuple(itertools.product((0, 1), repeat=VARIABLES))
  matrix = np.asarray([features(row) for row in rows], dtype=float)
  valid_rows = tuple(
    inputs + state_code(inputs)
    for inputs in itertools.product((0, 1), repeat=INPUT_WIDTH)
  )
  valid_indices = np.asarray([
    sum(bit << (VARIABLES - index - 1) for index, bit in enumerate(row))
    for row in valid_rows
  ])
  # itertools.product is lexicographic with the last coordinate changing
  # fastest, hence the big-endian row-index conversion above.
  equality = matrix[valid_indices]
  kernel = null_space(equality)
  invalid_indices = np.setdiff1d(
    np.arange(len(rows)), valid_indices, assume_unique=True
  )
  invalid = matrix[invalid_indices]
  distances = np.linalg.norm(invalid @ kernel, axis=1)
  span_collisions = int(np.count_nonzero(distances < 1e-8))
  result = None
  coefficients: tuple[int, ...] = ()
  if span_collisions == 0 and kernel.shape[1]:
    result = linprog(
      np.zeros(matrix.shape[1]),
      A_ub=-csr_array(invalid),
      b_ub=-np.ones(len(invalid)),
      A_eq=csr_array(equality),
      b_eq=np.zeros(len(equality)),
      bounds=(None, None),
      method="highs",
    )
    if result.success:
      fractions = tuple(
        Fraction(float(value)).limit_denominator(1_000_000)
        for value in result.x
      )
      denominator = lcm(*(value.denominator for value in fractions))
      coefficients = tuple(int(value * denominator) for value in fractions)
      energies = matrix.astype(np.int64) @ np.asarray(
        coefficients, dtype=np.int64
      )
      if (
          np.any(energies[valid_indices] != 0)
          or np.any(energies[invalid_indices] <= 0)
      ):
        raise AssertionError("rationalized separator failed exact enumeration")
  status = (
    "sat" if coefficients
    else "span-collision-unsat" if span_collisions
    else "lp-unsat"
  )
  payload = {
    "format": "cryptoqubo.power-two-joint-state-merge.v1",
    "exponent": EXPONENT,
    "input_width": INPUT_WIDTH,
    "information_state_width": EXPONENT - 6,
    "unmerged_state_coordinates": len(MAJORITIES) + len(STATE_WEIGHTS),
    "merged_state_coordinates": OUTPUT_WIDTH,
    "exposure_overhead": OUTPUT_WIDTH - (EXPONENT - 6),
    "merged_weight": 16,
    "merged_source_coordinates": [1, 3, 5],
    "output_weights_mod_32": list(OUTPUT_WEIGHTS),
    "valid_rows": len(valid_rows),
    "invalid_rows": len(invalid_indices),
    "valid_feature_rank": int(np.linalg.matrix_rank(equality)),
    "quadratic_feature_count": matrix.shape[1],
    "nullity": int(kernel.shape[1]),
    "span_collisions": span_collisions,
    "status": status,
    "coefficients": list(coefficients),
    "quality": (
      {
        "max_abs": max(map(abs, coefficients[:-1]), default=0),
        "nnz": sum(value != 0 for value in coefficients[:-1]),
        "l1": sum(map(abs, coefficients[:-1])),
      }
      if coefficients else None
    ),
    "seconds": time.perf_counter() - started,
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  print(rendered, end="")
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()
