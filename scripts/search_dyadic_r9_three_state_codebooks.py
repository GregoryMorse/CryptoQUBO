#!/usr/bin/env python3
"""Enumerate all three-digit radix codebooks for the r=9 correction residue."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix
import sympy as sp

from search_dyadic_r9_three_correction_tile import features, majority


def correction_residue(inputs: tuple[int, ...]) -> int:
  x0, x1, x2, x3, x4 = inputs
  return (
    4 * majority(x0, x1, x4)
    + 6 * majority(x0, x1, x3)
    + 7 * majority(x0, x1, x2)
    + 4 * majority(x0, x2, x3)
  ) % 8


def separator(
    valid_rows: tuple[tuple[int, ...], ...],
    *,
    integer_bound: int | None,
    time_limit: float,
) -> tuple[int, tuple[int | float, ...] | None]:
  valid_set = set(valid_rows)
  rows = tuple(itertools.product((0, 1), repeat=8))
  matrix = np.asarray([features(row) for row in rows], dtype=float)
  valid = np.asarray([row in valid_set for row in rows])
  result = milp(
    c=np.zeros(matrix.shape[1]),
    integrality=(
      np.zeros(matrix.shape[1])
      if integer_bound is None else np.ones(matrix.shape[1])
    ),
    bounds=(
      Bounds(-np.inf, np.inf)
      if integer_bound is None
      else Bounds(-integer_bound, integer_bound)
    ),
    constraints=LinearConstraint(
      csc_matrix(matrix),
      np.where(valid, 0.0, 1.0),
      np.where(valid, 0.0, np.inf),
    ),
    options={"time_limit": time_limit, "presolve": True},
  )
  if result.x is None:
    return int(result.status), None
  values = tuple(
    int(round(value)) if integer_bound is not None else float(value)
    for value in result.x
  )
  return int(result.status), values


def exact_span_collision(
    valid_rows: tuple[tuple[int, ...], ...]
) -> tuple[int, ...] | None:
  valid_set = set(valid_rows)
  valid_features = sp.Matrix([features(row) for row in valid_rows])
  nullspace = valid_features.nullspace()
  for row in itertools.product((0, 1), repeat=8):
    if row in valid_set:
      continue
    feature = sp.Matrix([features(row)])
    if all((feature * vector)[0] == 0 for vector in nullspace):
      return row
  return None


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--integer-bound", type=int, default=2)
  parser.add_argument("--time-limit", type=float, default=30.0)
  parser.add_argument("--output", type=Path)
  parser.add_argument("--exact-span-screen", action="store_true")
  args = parser.parse_args()

  input_rows = tuple(itertools.product((0, 1), repeat=5))
  residues = tuple(correction_residue(row) for row in input_rows)
  candidates = []
  radix_codebooks_tested = 0
  exact_obstructions = []
  for weights in itertools.combinations_with_replacement(range(1, 8), 3):
    subset_map: dict[int, list[tuple[int, int, int]]] = {
      value: [] for value in range(8)
    }
    for bits in itertools.product((0, 1), repeat=3):
      subset_map[sum(bit * weight for bit, weight in zip(bits, weights)) % 8].append(bits)
    for offset in range(8):
      choices = tuple(subset_map[(value - offset) % 8] for value in residues)
      if any(not options for options in choices):
        continue
      # The correction residue assumes all eight values, so every feasible
      # three-bit radix is necessarily unambiguous.
      if any(len(options) != 1 for options in choices):
        raise AssertionError("unexpected ambiguous complete three-bit radix")
      radix_codebooks_tested += 1
      outputs = tuple(options[0] for options in choices)
      valid_rows = tuple(
        inputs + output for inputs, output in zip(input_rows, outputs)
      )
      continuous_status, continuous = separator(
        valid_rows, integer_bound=None, time_limit=args.time_limit
      )
      if continuous is None:
        if args.exact_span_screen:
          collision = exact_span_collision(valid_rows)
          if collision is not None:
            exact_obstructions.append({
              "weights_mod_8": list(weights),
              "offset_mod_8": offset,
              "invalid_row": list(collision),
            })
        continue
      integer_status, integer = separator(
        valid_rows,
        integer_bound=args.integer_bound,
        time_limit=args.time_limit,
      )
      candidates.append({
        "weights_mod_8": list(weights),
        "weights_mod_512": [64 * weight for weight in weights],
        "offset_mod_8": offset,
        "constant_weight_mod_512": (1 + 64 * offset) % 512,
        "continuous_status": continuous_status,
        "integer_status": integer_status,
        "integer_bound": args.integer_bound,
        "integer_coefficients": list(integer) if integer is not None else None,
        "state_codebook": [list(output) for output in outputs],
      })

  payload = {
    "status": "sat" if candidates else "no-quadratic-three-radix-codebook",
    "correction_residues_seen": sorted(set(residues)),
    "radix_codebooks_tested": radix_codebooks_tested,
    "exact_row_span_obstructions": len(exact_obstructions),
    "quadratically_exposable_candidates": len(candidates),
    "integer_bound_candidates": sum(
      candidate["integer_coefficients"] is not None
      for candidate in candidates
    ),
    "candidates": candidates,
    "exact_obstructions": exact_obstructions,
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  print(json.dumps({key: payload[key] for key in (
    "status", "correction_residues_seen",
    "radix_codebooks_tested", "quadratically_exposable_candidates",
    "integer_bound_candidates", "exact_row_span_obstructions"
  )}))
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()
