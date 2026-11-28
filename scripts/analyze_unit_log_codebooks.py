#!/usr/bin/env python3
"""Describe learned unit-log auxiliary codebooks as Boolean functions.

For each exact result, this reports both the algebraic normal form (ANF) in
the normalized input bits and a minimum-weight quadratic GF(2) expression in
the visible ``z`` and ``e`` bits, when one exists.  The latter is especially
useful for recognizing a solver-selected auxiliary as a semantic carry/state
coordinate rather than an arbitrary truth table.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import hstack, identity

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_power_two_unit_log_qubo import _graph


def _sat_attempt(path: Path) -> dict[str, object]:
  attempts = json.loads(path.read_text(encoding="utf-8"))["attempts"]
  return next(
    attempt for attempt in reversed(attempts)
    if attempt.get("status") == "sat"
  )


def _witnesses(attempt: dict[str, object]) -> list[list[int]]:
  rows = attempt.get("selected_auxiliary_codebook")
  if rows is None:
    rows = attempt["zero_witnesses"]
  return rows


def _anf(values: list[int]) -> list[int]:
  coefficients = values[:]
  width = (len(values) - 1).bit_length()
  for bit in range(width):
    for mask in range(1 << width):
      if mask & (1 << bit):
        coefficients[mask] ^= coefficients[mask ^ (1 << bit)]
  return [mask for mask, value in enumerate(coefficients) if value]


def _monomial(mask: int, names: list[str]) -> str:
  factors = [name for bit, name in enumerate(names) if mask & (1 << bit)]
  return "*".join(factors) if factors else "1"


def _minimum_xor_expression(
    feature_matrix: np.ndarray,
    values: np.ndarray,
    labels: list[str],
    timeout: float,
) -> list[str] | None:
  feature_count = feature_matrix.shape[1]
  # feature_matrix*q - 2*k == values implements equality over GF(2).
  constraint_matrix = hstack((
    feature_matrix,
    -2 * identity(len(feature_matrix), format="csc", dtype=np.int8),
  ), format="csc")
  objective = np.r_[np.ones(feature_count), np.zeros(len(feature_matrix))]
  result = milp(
    objective,
    integrality=np.ones(feature_count + len(feature_matrix)),
    bounds=Bounds(
      np.zeros(feature_count + len(feature_matrix)),
      np.r_[
        np.ones(feature_count),
        np.full(len(feature_matrix), (feature_count + 1) // 2),
      ],
    ),
    constraints=LinearConstraint(constraint_matrix, values, values),
    options={"presolve": True, "time_limit": timeout},
  )
  if result.x is None:
    return None
  return [
    label for label, chosen in zip(labels, result.x[:feature_count])
    if chosen > 0.5
  ]


def _minimum_quadratic_expression(
    originals: np.ndarray,
    values: np.ndarray,
    names: list[str],
    timeout: float,
) -> list[str] | None:
  columns = [np.ones(len(originals), dtype=np.int8)]
  labels = ["1"]
  for first, name in enumerate(names):
    columns.append(originals[:, first])
    labels.append(name)
  for first in range(len(names)):
    for second in range(first + 1, len(names)):
      columns.append(originals[:, first] * originals[:, second])
      labels.append(f"{names[first]}*{names[second]}")
  return _minimum_xor_expression(
    np.column_stack(columns), values, labels, timeout
  )


def _minimum_carry_expression(
    exponent: int,
    values: np.ndarray,
    timeout: float,
    generator: int = 5,
) -> list[str] | None:
  width = exponent - 2
  lookahead = 3
  extended_width = width + lookahead
  extended = _graph(exponent + lookahead, generator)
  columns = [np.ones(1 << width, dtype=np.int8)]
  labels = ["1"]
  for bit in range(2, extended_width):
    z = np.asarray([(value >> bit) & 1 for value in range(1 << width)])
    carry = np.asarray([
      extended[value][bit] ^ extended[value][extended_width + bit]
      for value in range(1 << width)
    ])
    columns.extend((z, carry, z * carry))
    labels.extend((f"z{bit}", f"c{bit}", f"z{bit}*c{bit}"))
  return _minimum_xor_expression(
    np.column_stack(columns), values, labels, timeout
  )


def _minimum_carry_quadratic_expression(
    exponent: int,
    values: np.ndarray,
    timeout: float,
    generator: int = 5,
) -> list[str] | None:
  width = exponent - 2
  graph = _graph(exponent, generator)
  semantic_columns = []
  semantic_labels = []
  for bit in range(width):
    semantic_columns.append(np.asarray([row[bit] for row in graph]))
    semantic_labels.append(f"z{bit}")
  for bit in range(2, width):
    semantic_columns.append(np.asarray([
      row[bit] ^ row[width + bit] for row in graph
    ]))
    semantic_labels.append(f"c{bit}")
  columns = [np.ones(1 << width, dtype=np.int8), *semantic_columns]
  labels = ["1", *semantic_labels]
  for first in range(len(semantic_columns)):
    for second in range(first + 1, len(semantic_columns)):
      columns.append(semantic_columns[first] * semantic_columns[second])
      labels.append(
        f"{semantic_labels[first]}*{semantic_labels[second]}"
      )
  return _minimum_xor_expression(
    np.column_stack(columns), values, labels, timeout
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("paths", type=Path, nargs="+")
  parser.add_argument("--timeout", type=float, default=60)
  args = parser.parse_args()
  for path in args.paths:
    attempt = _sat_attempt(path)
    exponent = int(attempt["exponent"])
    generator = int(attempt.get("generator", 5))
    width = exponent - 2
    auxiliary_bits = int(attempt["auxiliary_variables"])
    rows = _witnesses(attempt)
    rows.sort(key=lambda row: sum(int(row[bit]) << bit for bit in range(width)))
    originals = np.asarray(
      [row[:2 * width] for row in rows], dtype=np.int8
    )
    names = (
      [f"z{bit}" for bit in range(width)]
      + [f"e{bit}" for bit in range(width)]
    )
    print(
      f"{path}: r={exponent}, generator={generator}, "
      f"auxiliaries={auxiliary_bits}"
    )
    for auxiliary in range(auxiliary_bits):
      values = [int(row[2 * width + auxiliary]) for row in rows]
      monomials = _anf(values)
      anf_text = " + ".join(
        _monomial(mask, names[:width]) for mask in monomials
      ) or "0"
      quadratic = _minimum_quadratic_expression(
        originals, np.asarray(values), names, args.timeout
      )
      quadratic_text = (
        " + ".join(quadratic) if quadratic is not None else "none"
      )
      carry = _minimum_carry_expression(
        exponent, np.asarray(values), args.timeout, generator
      )
      carry_text = " + ".join(carry) if carry is not None else "none"
      carry_quadratic = _minimum_carry_quadratic_expression(
        exponent, np.asarray(values), args.timeout, generator
      )
      carry_quadratic_text = (
        " + ".join(carry_quadratic)
        if carry_quadratic is not None else "none"
      )
      print(f"  a{auxiliary} ANF[{len(monomials)}]: {anf_text}")
      print(f"  a{auxiliary} quadratic: {quadratic_text}")
      print(f"  a{auxiliary} carry atoms: {carry_text}")
      print(f"  a{auxiliary} carry quadratic: {carry_quadratic_text}")
    extended = _graph(exponent + 1, generator)
    next_carry = np.asarray([
      extended[value][width] ^ extended[value][width + 1 + width]
      for value in range(1 << width)
    ])
    state = np.asarray(rows, dtype=np.int8)
    state_names = names + [f"a{bit}" for bit in range(auxiliary_bits)]
    transition = _minimum_quadratic_expression(
      state, next_carry, state_names, args.timeout
    )
    transition_text = (
      " + ".join(transition) if transition is not None else "none"
    )
    print(f"  next carry c{width}: {transition_text}")


if __name__ == "__main__":
  main()
