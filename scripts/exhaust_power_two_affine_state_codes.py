#!/usr/bin/env python3
"""Exhaust minimal dyadic state radices over every affine gauge at r=9.

The earlier three-coordinate obstruction fixed the canonical nonlinear
remainder.  This control permits

    S(a) = sum_i beta_i*a_i + sum_j w_j*z_j  (mod 8),

where ``(w0,w1,w2)`` is every complete three-coordinate radix, up to output
permutation.  Its subset sums are unique, so each affine gauge determines one
codeword per input.  The exact continuous ideal-QUBO LP then decides whether
that graph is quadratically exposable at any coefficient scale.

The constant affine term is fixed to zero without loss: a complete radix
represents it uniquely, complementing those output coordinates absorbs the
constant while negating their weights, and the enumerated weight family is
closed under negation modulo eight.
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

EXPONENT = 9
INPUT_WIDTH = 5
MODULUS = 8
STATE_WIDTH = 3
VARIABLES = INPUT_WIDTH + STATE_WIDTH


def nonlinear_state(exponent: int, mask: int) -> int:
  """Return the inverse chart after removing its affine shell, divided by 64."""
  modulus = 1 << exponent
  singleton = tuple(
    (pow(1 + (1 << (index + 1)), -1, modulus) - 1) % modulus
    for index in range(exponent - 1)
  )
  inverse = pow(1 + 2 * mask, -1, modulus)
  affine = 1 + sum(
    singleton[index]
    for index in range(exponent - 1) if mask & (1 << index)
  )
  remainder = (inverse - affine) % modulus
  if remainder % 64:
    raise AssertionError("nonlinear inverse remainder lost its factor 64")
  return remainder // 64


def features(bits: tuple[int, ...]) -> tuple[int, ...]:
  return (
    *bits,
    *(bits[first] * bits[second]
      for first in range(VARIABLES)
      for second in range(first + 1, VARIABLES)),
    1,
  )


def complete_bases() -> tuple[tuple[int, int, int], ...]:
  return tuple(
    (odd, twice_odd, 4)
    for odd in (1, 3, 5, 7)
    for twice_odd in (2, 6)
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--basis-index", type=int, required=True)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  bases = complete_bases()
  if not 0 <= args.basis_index < len(bases):
    parser.error(f"require 0 <= basis-index < {len(bases)}")
  basis = bases[args.basis_index]
  decoder = {
    sum(weight * bit for weight, bit in zip(basis, word)) % MODULUS:
      word
    for word in itertools.product((0, 1), repeat=STATE_WIDTH)
  }
  if len(decoder) != MODULUS:
    raise AssertionError("enumerated state radix is not complete")

  rows = tuple(itertools.product((0, 1), repeat=VARIABLES))
  matrix = np.asarray([features(row) for row in rows], dtype=float)
  all_indices = np.arange(len(rows))
  input_rows = tuple(
    tuple((word >> bit) & 1 for bit in range(INPUT_WIDTH))
    for word in range(1 << INPUT_WIDTH)
  )
  state_values = tuple(
    nonlinear_state(EXPONENT, word) for word in range(1 << INPUT_WIDTH)
  )
  started = time.perf_counter()
  lp_candidates = 0
  tested = 0
  winner = None
  coefficients: tuple[int, ...] = ()
  for beta in itertools.product(range(MODULUS), repeat=INPUT_WIDTH):
    tested += 1
    valid_rows = tuple(
      bits + decoder[
        (state - sum(value * bit for value, bit in zip(beta, bits)))
        % MODULUS
      ]
      for bits, state in zip(input_rows, state_values)
    )
    valid_indices = np.asarray([
      sum(bit << index for index, bit in enumerate(row))
      for row in valid_rows
    ])
    equality = matrix[valid_indices]
    kernel = null_space(equality)
    if not kernel.shape[1]:
      continue
    invalid_indices = np.setdiff1d(
      all_indices, valid_indices, assume_unique=True
    )
    invalid = matrix[invalid_indices]
    # An invalid row in the valid feature span is an exact immediate no-go.
    if np.any(np.linalg.norm(invalid @ kernel, axis=1) < 1e-8):
      continue
    lp_candidates += 1
    result = linprog(
      np.zeros(matrix.shape[1]),
      A_ub=-csr_array(invalid),
      b_ub=-np.ones(len(invalid)),
      A_eq=csr_array(equality),
      b_eq=np.zeros(len(equality)),
      bounds=(None, None),
      method="highs",
    )
    if not result.success:
      continue
    fractions = tuple(
      Fraction(float(value)).limit_denominator(100_000)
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
      raise AssertionError("rationalized affine-state separator failed")
    winner = beta
    break

  payload = {
    "format": "cryptoqubo.power-two-affine-state-exhaustion.v1",
    "exponent": EXPONENT,
    "basis_index": args.basis_index,
    "state_basis": list(basis),
    "affine_constant": 0,
    "affine_gauges_tested": tested,
    "lp_candidates": lp_candidates,
    "status": "sat" if winner is not None else "exhausted-unsat",
    "affine_weights": list(winner or ()),
    "coefficients": list(coefficients),
    "quality": (
      {
        "max_abs": max(map(abs, coefficients[:-1]), default=0),
        "nnz": sum(value != 0 for value in coefficients),
        "l1": sum(map(abs, coefficients)),
      }
      if coefficients else None
    ),
    "seconds": time.perf_counter() - started,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(payload))


if __name__ == "__main__":
  main()
