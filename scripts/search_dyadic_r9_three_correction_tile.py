#!/usr/bin/env python3
"""Search the compressed three-coordinate correction tile modulo 512.

The inverse polynomial at exponent nine contains four majority corrections

  256 M(0,1,4), 384 M(0,1,3), 448 M(0,1,2), 256 M(0,2,3).

Modulo 512 the two weight-256 terms combine into one Boolean coordinate,
because 256*(u+v) == 256*(u xor v).  This script asks whether the resulting
five-input/three-output graph has a bounded integer quadratic separator.
It is only an eight-variable, 256-row MILP and is therefore a much sharper
test than synthesizing the complete 21-variable modular leaf at once.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix


def majority(first: int, second: int, third: int) -> int:
  return int(first + second + third >= 2)


def correction_outputs(inputs: tuple[int, ...]) -> tuple[int, int, int]:
  x0, x1, x2, x3, x4 = inputs
  return (
    majority(x0, x1, x4) ^ majority(x0, x2, x3),
    majority(x0, x1, x3),
    majority(x0, x1, x2),
  )


def features(bits: tuple[int, ...]) -> tuple[int, ...]:
  return (
    *bits,
    *(
      bits[first] * bits[second]
      for first in range(len(bits))
      for second in range(first + 1, len(bits))
    ),
    1,
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--bound", type=int, default=2)
  parser.add_argument(
    "--continuous-unbounded",
    action="store_true",
    help="test existence of any real quadratic separator",
  )
  parser.add_argument("--time-limit", type=float, default=600.0)
  parser.add_argument("--output", type=Path)
  parser.add_argument(
    "--duplicated-inputs",
    action="store_true",
    help=(
      "include the five already-present input copies and jointly enforce "
      "copy equality plus the correction graph"
    ),
  )
  args = parser.parse_args()

  variable_count = 13 if args.duplicated_inputs else 8
  rows = tuple(itertools.product((0, 1), repeat=variable_count))
  matrix = np.asarray([features(row) for row in rows], dtype=float)
  if args.duplicated_inputs:
    valid = np.asarray([
      row[:5] == row[5:10]
      and row[10:] == correction_outputs(row[:5])
      for row in rows
    ])
  else:
    valid = np.asarray([
      row[5:] == correction_outputs(row[:5]) for row in rows
    ])

  # Valid graph rows have energy zero.  Invalid rows have energy at least one.
  lower = np.where(valid, 0.0, 1.0)
  upper = np.where(valid, 0.0, np.inf)
  result = milp(
    c=np.zeros(matrix.shape[1]),
    integrality=(
      np.zeros(matrix.shape[1])
      if args.continuous_unbounded
      else np.ones(matrix.shape[1])
    ),
    bounds=(
      Bounds(-np.inf, np.inf)
      if args.continuous_unbounded
      else Bounds(-args.bound, args.bound)
    ),
    constraints=LinearConstraint(csc_matrix(matrix), lower, upper),
    options={"time_limit": args.time_limit, "presolve": True},
  )
  payload: dict[str, object] = {
    "status": "sat" if result.x is not None else "unsat-or-timeout",
    "solver_status": int(result.status),
    "solver_message": str(result.message),
    "coefficient_bound": args.bound,
    "continuous_unbounded": args.continuous_unbounded,
    "variables": variable_count,
    "duplicated_inputs": args.duplicated_inputs,
    "valid_rows": int(valid.sum()),
    "all_rows": len(rows),
  }
  if result.x is not None:
    coefficients = tuple(int(round(value)) for value in result.x)
    energies = matrix @ np.asarray(coefficients)
    if not (
        np.all(energies[valid] == 0)
        and np.all(energies[~valid] >= 1)
    ):
      raise AssertionError("rounded integer certificate failed exact check")
    payload.update({
      "coefficients": list(coefficients),
      "max_abs": max(map(abs, coefficients)),
      "nnz": sum(value != 0 for value in coefficients),
      "l1": sum(map(abs, coefficients)),
      "minimum_invalid_energy": int(energies[~valid].min()),
    })
  rendered = json.dumps(payload, indent=2) + "\n"
  print(rendered, end="")
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()
