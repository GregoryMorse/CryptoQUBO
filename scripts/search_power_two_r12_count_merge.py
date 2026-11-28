#!/usr/bin/env python3
"""CEGAR-search an ideal QUBO for the exponent-12 equal-weight count merge.

Three signed-majority coordinates have normalized weight 48 modulo 64.
For Boolean values u,v,w,

    u + v + w = (u xor v xor w) + 2*majority(u,v,w),

so their three arithmetic coordinates can be replaced by two count digits of
weights 48 and 32.  This exact merge reduces the known 14-coordinate state
chart to 13.  The script separates its full 8-input/13-output graph with a
cutting-plane LP, enumerating all 2**21 assignments after every master solve.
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
from scipy.optimize import linprog
from scipy.sparse import csr_array


INPUT_WIDTH = 8
ORIGINAL_GATES = (
  ((0, 1, 2), (0, 1, 0), 25),
  ((0, 1, 3), (0, 1, 0), 50),
  ((0, 1, 4), (0, 1, 0), 36),
  ((0, 1, 5), (0, 1, 0), 40),
  ((0, 1, 6), (0, 0, 1), 48),
  ((0, 1, 7), (0, 1, 1), 32),
  ((0, 2, 3), (0, 0, 0), 28),
  ((0, 2, 4), (0, 0, 1), 40),
  ((0, 2, 5), (0, 0, 0), 48),
  ((0, 3, 4), (0, 1, 1), 16),
  ((1, 2, 3), (0, 0, 1), 8),
  ((1, 2, 4), (0, 1, 0), 48),
  ((1, 2, 6), (0, 0, 1), 32),
  ((2, 3, 5), (0, 0, 1), 32),
)
MERGED_INDICES = (4, 8, 11)
OUTPUT_WEIGHTS = (
  *(weight for index, (_inputs, _complements, weight)
    in enumerate(ORIGINAL_GATES) if index not in MERGED_INDICES),
  48,
  32,
)
OUTPUT_WIDTH = len(OUTPUT_WEIGHTS)
VARIABLES = INPUT_WIDTH + OUTPUT_WIDTH
FIRST, SECOND = np.triu_indices(VARIABLES, 1)
FEATURES = VARIABLES + len(FIRST) + 1


def gate_values(inputs: tuple[int, ...]) -> tuple[int, ...]:
  return tuple(
    int(sum(inputs[index] ^ complement
            for index, complement in zip(indices, complements)) >= 2)
    for indices, complements, _weight in ORIGINAL_GATES
  )


def state_code(inputs: tuple[int, ...]) -> tuple[int, ...]:
  gates = gate_values(inputs)
  total = sum(gates[index] for index in MERGED_INDICES)
  outputs = (
    *(gates[index] for index in range(len(gates))
      if index not in MERGED_INDICES),
    total & 1,
    int(total >= 2),
  )
  before = sum(
    value * weight
    for value, (_indices, _complements, weight)
    in zip(gates, ORIGINAL_GATES)
  ) % 64
  after = sum(
    value * weight for value, weight in zip(outputs, OUTPUT_WEIGHTS)
  ) % 64
  if before != after:
    raise AssertionError("count merge changed the arithmetic state")
  return outputs


def features(rows: np.ndarray) -> np.ndarray:
  rows = np.asarray(rows, dtype=np.int8)
  return np.concatenate((
    rows,
    rows[:, FIRST] * rows[:, SECOND],
    np.ones((len(rows), 1), dtype=np.int8),
  ), axis=1)


def rows_from_indices(indices: np.ndarray) -> np.ndarray:
  return ((indices[:, None] >> np.arange(VARIABLES)) & 1).astype(np.int8)


def row_index(row: tuple[int, ...] | np.ndarray) -> int:
  return sum(int(bit) << index for index, bit in enumerate(row))


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--output", type=Path)
  parser.add_argument("--batch-size", type=int, default=65536)
  parser.add_argument("--cuts-per-round", type=int, default=4096)
  parser.add_argument("--maximum-rounds", type=int, default=200)
  args = parser.parse_args()
  started = time.perf_counter()
  valid_rows = tuple(
    inputs + state_code(inputs)
    for inputs in itertools.product((0, 1), repeat=INPUT_WIDTH)
  )
  valid_indices = {row_index(row) for row in valid_rows}
  equality = features(np.asarray(valid_rows, dtype=np.int8))

  cut_indices: set[int] = set()
  # A useful deterministic seed: every one-output-bit corruption.
  for row in valid_rows:
    for output in range(INPUT_WIDTH, VARIABLES):
      wrong = list(row)
      wrong[output] ^= 1
      cut_indices.add(row_index(wrong))

  history = []
  result = None
  coefficients = None
  total_assignments = 1 << VARIABLES
  for round_number in range(1, args.maximum_rounds + 1):
    ordered_cuts = np.asarray(sorted(cut_indices), dtype=np.int64)
    inequality = features(rows_from_indices(ordered_cuts))
    result = linprog(
      np.zeros(FEATURES),
      A_ub=-csr_array(inequality),
      b_ub=-np.ones(len(inequality)),
      A_eq=csr_array(equality),
      b_eq=np.zeros(len(equality)),
      bounds=(None, None),
      method="highs",
    )
    if not result.success:
      history.append({
        "round": round_number,
        "cuts": len(cut_indices),
        "master": "infeasible",
      })
      break
    coefficients = result.x
    worst: list[tuple[float, int]] = []
    violations = 0
    minimum = float("inf")
    for start in range(0, total_assignments, args.batch_size):
      indices = np.arange(
        start, min(total_assignments, start + args.batch_size),
        dtype=np.int64,
      )
      energy = features(rows_from_indices(indices)) @ coefficients
      for index in valid_indices:
        if start <= index < start + len(indices):
          energy[index - start] = np.inf
      minimum = min(minimum, float(np.min(energy)))
      positions = np.flatnonzero(energy < 1 - 1e-7)
      violations += len(positions)
      if len(positions):
        take = min(args.cuts_per_round, len(positions))
        chosen = positions[
          np.argpartition(energy[positions], take - 1)[:take]
        ]
        worst.extend(
          (float(energy[position]), int(indices[position]))
          for position in chosen
        )
    new_cuts = 0
    for _energy, index in sorted(worst)[:args.cuts_per_round]:
      if index not in cut_indices and index not in valid_indices:
        cut_indices.add(index)
        new_cuts += 1
    history.append({
      "round": round_number,
      "cuts": len(cut_indices),
      "violating_assignments": violations,
      "new_cuts": new_cuts,
      "minimum_invalid_energy": minimum,
    })
    print(json.dumps(history[-1]), flush=True)
    if violations == 0:
      break
    if new_cuts == 0:
      raise AssertionError("CEGAR stalled with unrecorded violations")

  closed = bool(history and history[-1].get("violating_assignments") == 0)
  integer_coefficients: tuple[int, ...] = ()
  if closed and coefficients is not None:
    fractions = tuple(
      Fraction(float(value)).limit_denominator(1_000_000)
      for value in coefficients
    )
    denominator = lcm(*(value.denominator for value in fractions))
    # Guard against pathological floating-point rationalization.  Integer
    # polishing can be run separately if this denominator is too large.
    if denominator < 1 << 31:
      integer_coefficients = tuple(
        int(value * denominator) for value in fractions
      )

  payload = {
    "format": "cryptoqubo.power-two-r12-count-merge.v1",
    "exponent": 12,
    "input_width": INPUT_WIDTH,
    "original_state_coordinates": len(ORIGINAL_GATES),
    "merged_state_coordinates": OUTPUT_WIDTH,
    "information_state_width": 6,
    "exposure_overhead": OUTPUT_WIDTH - 6,
    "merged_original_indices": list(MERGED_INDICES),
    "output_weights_mod_64": list(OUTPUT_WEIGHTS),
    "status": (
      "sat" if closed else
      "master-infeasible" if result is not None and not result.success else
      "round-limit"
    ),
    "history": history,
    "continuous_coefficients": (
      [float(value) for value in coefficients]
      if closed and coefficients is not None else []
    ),
    "integer_coefficients": list(integer_coefficients),
    "quality": (
      {
        "continuous_max_abs": float(np.max(np.abs(coefficients[:-1]))),
        "continuous_nnz": int(np.count_nonzero(np.abs(coefficients[:-1]) > 1e-9)),
        "integer_max_abs": max(map(abs, integer_coefficients[:-1]), default=0),
      }
      if closed and coefficients is not None else None
    ),
    "seconds": time.perf_counter() - started,
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
