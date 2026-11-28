#!/usr/bin/env python3
"""Search sparse redundant checks that quadratically expose inverse state.

The minimal arithmetic state ``S_r`` has ``r-6`` binary digits but its direct
graph is not an ideal quadratic zero set from ``r=8``.  This experiment keeps
those radix digits and adds unsigned checks ``a_i AND s_j``.  For each check
set it solves the complete continuous ideal-QUBO feasibility problem, then
rationalizes and exhaustively verifies the returned separator.

The checks are ordinary auxiliaries, not extra arithmetic state.  A bounded
number per new state digit would provide the sought linear exposure; growth
like all state pairs would not.  The script therefore records exact positive
codebooks without extrapolating their finite counts.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import itertools
import json
from math import lcm
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_array

from analyze_power_two_mobius_state_width import nonlinear_state


def features(bits: tuple[int, ...]) -> tuple[int, ...]:
  return (
    *bits,
    *(bits[first] * bits[second]
      for first in range(len(bits))
      for second in range(first + 1, len(bits))),
    1,
  )


def base_graph(exponent: int) -> tuple[tuple[int, ...], ...]:
  input_width = exponent - 4
  state_width = exponent - 6
  rows = []
  for word in range(1 << input_width):
    state = nonlinear_state(exponent, word)
    rows.append(
      tuple((word >> bit) & 1 for bit in range(input_width))
      + tuple((state >> bit) & 1 for bit in range(state_width))
    )
  return tuple(rows)


def lifted_graph(
    rows: tuple[tuple[int, ...], ...],
    checks: tuple[tuple[int, int], ...],
) -> set[tuple[int, ...]]:
  return {
    row + tuple(row[first] & row[second] for first, second in checks)
    for row in rows
  }


def separator(
    base_rows: tuple[tuple[int, ...], ...],
    checks: tuple[tuple[int, int], ...],
) -> tuple[int, ...] | None:
  graph = lifted_graph(base_rows, checks)
  width = len(next(iter(graph)))
  rows = tuple(itertools.product((0, 1), repeat=width))
  matrix = np.asarray([features(row) for row in rows], dtype=np.int8)
  valid = np.asarray([row in graph for row in rows])
  equality = matrix[valid]
  if np.linalg.matrix_rank(equality) >= matrix.shape[1]:
    return None
  result = linprog(
    np.zeros(matrix.shape[1]),
    A_ub=-csr_array(matrix[~valid]),
    b_ub=-np.ones((~valid).sum()),
    A_eq=csr_array(equality),
    b_eq=np.zeros(valid.sum()),
    bounds=(None, None),
    method="highs",
  )
  if not result.success:
    return None
  fractions = tuple(
    Fraction(float(value)).limit_denominator(100_000)
    for value in result.x
  )
  denominator = lcm(*(value.denominator for value in fractions))
  coefficients = tuple(int(value * denominator) for value in fractions)
  energies = matrix @ np.asarray(coefficients, dtype=np.int64)
  if np.any(energies[valid] != 0) or np.any(energies[~valid] <= 0):
    raise AssertionError("rationalized checksum separator failed exactly")
  return coefficients


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("exponent", type=int)
  parser.add_argument("--checks", type=int, required=True)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if not 8 <= args.exponent <= 10:
    parser.error("the exhaustive scanner currently supports 8 <= r <= 10")
  input_width = args.exponent - 4
  state_width = args.exponent - 6
  base_rows = base_graph(args.exponent)
  candidates = tuple(
    (input_bit, input_width + state_bit)
    for input_bit in range(input_width)
    for state_bit in range(state_width)
  )
  tested = 0
  winner = None
  coefficients = None
  for checks in itertools.combinations(candidates, args.checks):
    tested += 1
    coefficients = separator(base_rows, checks)
    if coefficients is not None:
      winner = checks
      break
  result = {
    "format": "cryptoqubo.power-two-state-checksum-lift.v1",
    "exponent": args.exponent,
    "input_low_bits": input_width,
    "state_bits": state_width,
    "checksum_bits": args.checks,
    "candidate_family": "unsigned input-bit AND state-bit",
    "candidate_sets_tested": tested,
    "status": "sat" if winner is not None else "unsat-in-family",
    "checks": [list(check) for check in winner or ()],
    "total_tile_variables": (
      input_width + state_width + args.checks
    ),
    "coefficients": list(coefficients or ()),
    "quality": (
      {
        "max_abs": max(map(abs, coefficients[:-1]), default=0),
        "nnz": sum(value != 0 for value in coefficients),
        "l1": sum(map(abs, coefficients)),
      }
      if coefficients is not None else None
    ),
  }
  rendered = json.dumps(result, indent=2) + "\n"
  print(rendered, end="")
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()
