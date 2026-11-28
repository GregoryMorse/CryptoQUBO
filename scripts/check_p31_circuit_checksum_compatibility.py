#!/usr/bin/env python3
"""Test whether the known p=31 higher circuit survives one checksum class."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path

import numpy as np


def bits(value: int, width: int) -> tuple[int, ...]:
  return tuple((value >> bit) & 1 for bit in range(width))


def exact_nonzero_null_vector(matrix: np.ndarray, modulus: int):
  """Exhaust the q^rank syndrome space with nonzero coordinates only."""
  matrix = np.asarray(matrix, dtype=np.int16) % modulus
  equations, variables = matrix.shape
  powers = modulus ** np.arange(equations, dtype=np.int64)
  state_count = modulus ** equations
  states = np.arange(state_count, dtype=np.int64)
  digits = ((states[:, None] // powers[None, :]) % modulus).astype(np.int16)
  reachable = np.zeros(state_count, dtype=bool)
  reachable[0] = True
  predecessor_states = []
  predecessor_coefficients = []
  for variable in range(variables):
    previous = np.flatnonzero(reachable)
    next_reachable = np.zeros(state_count, dtype=bool)
    previous_for_state = np.full(state_count, -1, dtype=np.int32)
    coefficient_for_state = np.zeros(state_count, dtype=np.int16)
    column = matrix[:, variable]
    for coefficient in range(1, modulus):
      shifted = (digits[previous] + coefficient * column) % modulus
      targets = shifted @ powers
      unique, first = np.unique(targets, return_index=True)
      unseen = unique[~next_reachable[unique]]
      if len(unseen):
        positions = first[~next_reachable[unique]]
        next_reachable[unseen] = True
        previous_for_state[unseen] = previous[positions]
        coefficient_for_state[unseen] = coefficient
    predecessor_states.append(previous_for_state)
    predecessor_coefficients.append(coefficient_for_state)
    reachable = next_reachable
  if not reachable[0]:
    return None
  vector = [0] * variables
  state = 0
  for variable in range(variables - 1, -1, -1):
    vector[variable] = int(predecessor_coefficients[variable][state])
    state = int(predecessor_states[variable][state])
  if state != 0 or any(value == 0 for value in vector):
    raise AssertionError("invalid exact checksum-nullspace reconstruction")
  return tuple(vector)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "--circuit",
    type=Path,
    default=Path("research_results/linear_leaf/p31_quotient_farkas_sparse.json"),
  )
  parser.add_argument("--checksum-modulus", type=int, default=11)
  parser.add_argument("--trials", type=int, default=2_000_000)
  parser.add_argument("--batch-size", type=int, default=8192)
  parser.add_argument("--seed", type=int, default=3111)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  source = json.loads(args.circuit.read_text(encoding="utf-8"))
  modulus = int(source["modulus"])
  width = int(source["residue_bits"])
  quotient_weights = tuple(map(int, source["quotient_weights"]))
  upper = tuple(
    bits(int(row["x"]), width)
    + bits(int(row["y"]), width)
    + tuple(map(int, row["q_bits"]))
    for row in source["rows"] if row["kind"] == "upper"
  )
  variable_count = len(upper[0])
  groups = {}
  quotient_words = tuple(itertools.product((0, 1), repeat=len(quotient_weights)))
  for left in range(1, modulus):
    right = pow(left, -1, modulus)
    quotient = (left * right - 1) // modulus
    groups[(left, right)] = tuple(
      bits(left, width) + bits(right, width) + word
      for word in quotient_words
      if sum(weight * bit for weight, bit in zip(quotient_weights, word))
      == quotient
    )

  ordered_groups = tuple(sorted(groups.items()))
  rows = np.asarray([
    row for _semantic, choices in ordered_groups for row in choices
  ], dtype=np.int16)
  group_ids = np.asarray([
    group
    for group, (_semantic, choices) in enumerate(ordered_groups)
    for _row in choices
  ], dtype=np.int16)
  upper_matrix = np.asarray(upper, dtype=np.int16)
  q = args.checksum_modulus
  difference_matrix = (upper_matrix[1:] - upper_matrix[[0]]) % q
  upper_hyperplane_vector = exact_nonzero_null_vector(
    difference_matrix, q
  )
  rng = np.random.default_rng(args.seed)
  found = None
  equality_candidates = 0
  completed = 0
  while completed < args.trials and found is None:
    count = min(args.batch_size, args.trials - completed)
    coefficients = rng.integers(
      1, q, size=(count, variable_count), dtype=np.int16
    )
    upper_residues = (upper_matrix @ coefficients.T) % q
    compatible = np.flatnonzero(np.all(
      upper_residues == upper_residues[[0], :], axis=0
    ))
    equality_candidates += len(compatible)
    if len(compatible):
      selected = coefficients[compatible]
      residues = (rows @ selected.T) % q
      constants = upper_residues[0, compatible]
      coverage = np.zeros(
        (len(compatible), len(ordered_groups)), dtype=bool
      )
      np.logical_or.at(
        coverage,
        (
          np.broadcast_to(
            np.arange(len(compatible))[:, None], residues.T.shape
          ),
          np.broadcast_to(group_ids[None, :], residues.T.shape),
        ),
        residues.T == constants[:, None],
      )
      winners = np.flatnonzero(coverage.all(axis=1))
      if len(winners):
        winner = int(winners[0])
        found = {
          "trial": completed + int(compatible[winner]),
          "constant": int(constants[winner]),
          "coefficients": tuple(map(int, selected[winner])),
        }
    completed += count

  result = {
    "format": "cryptoqubo.p31-circuit-checksum-compatibility.v1",
    "status": "compatible" if found else "not_found",
    "checksum_modulus": q,
    "trials": completed,
    "circuit_upper_rows": len(upper),
    "semantic_groups": len(groups),
    "equality_candidates": equality_candidates,
    "upper_hyperplane_status": (
      "compatible" if upper_hyperplane_vector else "exact_unsat"
    ),
    "upper_hyperplane_coefficients": upper_hyperplane_vector,
    "certificate": found,
    "interpretation": (
      "The known higher circuit can survive the checksum restriction."
      if found else
      "Exact syndrome DP proves that no all-nonzero q=11 checksum "
      "hyperplane contains all six upper circuit rows."
      if upper_hyperplane_vector is None else
      "The circuit rows share a checksum, but no full-fiber compatibility "
      "certificate was found; that latter result is not UNSAT."
    ),
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
