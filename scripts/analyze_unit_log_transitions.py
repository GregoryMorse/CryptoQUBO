#!/usr/bin/env python3
"""Recover sparse recurrences between learned unit-log QUBO codebooks.

Auxiliary names chosen independently at successive widths are gauge
coordinates, so comparing their truth tables literally can hide a compact
state update.  This script expresses each target coordinate, and each old
coordinate's target/source XOR delta, in a shared quadratic GF(2) algebra:

  target ``z,e`` bits, preceding learned state bits, and the Lucas/Mahler
  ``lucas``, ``old_carry``, and ``carry`` phase signals.

The resulting formulas are exact on the complete valid conversion graph.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.analyze_unit_log_codebooks import _minimum_quadratic_expression
from scripts.search_power_two_unit_log_qubo import _graph


def _sat_attempt(path: Path) -> dict[str, object]:
  attempts = json.loads(path.read_text(encoding="utf-8"))["attempts"]
  return next(
    attempt for attempt in reversed(attempts)
    if attempt.get("status") == "sat"
  )


def _codebook(
    attempt: dict[str, object],
) -> tuple[int, int, dict[int, tuple[int, ...]]]:
  exponent = int(attempt["exponent"])
  width = exponent - 2
  auxiliary_count = int(attempt["auxiliary_variables"])
  rows = attempt.get("selected_auxiliary_codebook")
  if rows is None:
    rows = attempt["zero_witnesses"]
  result = {}
  for row in rows:
    z = sum(int(row[bit]) << bit for bit in range(width))
    result[z] = tuple(
      int(value)
      for value in row[2 * width:2 * width + auxiliary_count]
    )
  if set(result) != set(range(1 << width)):
    raise ValueError("certificate does not contain one row per graph input")
  return exponent, auxiliary_count, result


def _transition_atoms(
    target_exponent: int,
    generator: int,
    source_labels: dict[int, tuple[int, ...]],
) -> tuple[np.ndarray, list[str], np.ndarray]:
  target_width = target_exponent - 2
  source_width = target_width - 1
  graph = _graph(target_exponent, generator)
  rows = []
  old_states = []
  order = (target_exponent - 1) // 2
  for original in graph:
    low_z = sum(
      int(original[bit]) << bit for bit in range(source_width)
    )
    exponent_value = sum(
      int(original[target_width + bit]) << bit
      for bit in range(target_width)
    )
    lucas = (
      int((exponent_value & order) == order)
      if target_exponent & 1 else 0
    )
    carry = int(
      original[target_width - 1]
      ^ original[2 * target_width - 1]
    )
    old_carry = carry ^ lucas
    old_state = source_labels[low_z]
    rows.append((*original, *old_state, lucas, old_carry, carry))
    old_states.append(old_state)
  names = (
    [f"z{bit}" for bit in range(target_width)]
    + [f"e{bit}" for bit in range(target_width)]
    + [f"old_a{bit}" for bit in range(len(next(iter(source_labels.values()))))]
    + ["lucas", "old_carry", "carry"]
  )
  return (
    np.asarray(rows, dtype=np.int8),
    names,
    np.asarray(old_states, dtype=np.int8),
  )


def _format(formula: list[str] | None) -> str:
  if formula is None:
    return "none"
  return " + ".join(formula) or "0"


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("source", type=Path)
  parser.add_argument("target", type=Path)
  parser.add_argument("--timeout", type=float, default=60)
  args = parser.parse_args()

  source_attempt = _sat_attempt(args.source)
  target_attempt = _sat_attempt(args.target)
  source_exponent, source_auxiliaries, source_labels = _codebook(
    source_attempt
  )
  target_exponent, target_auxiliaries, target_labels = _codebook(
    target_attempt
  )
  if target_exponent != source_exponent + 1:
    parser.error("target exponent must be exactly one larger than source")
  if target_auxiliaries != source_auxiliaries + 1:
    parser.error("target must add exactly one auxiliary")
  source_generator = int(source_attempt.get("generator", 5))
  target_generator = int(target_attempt.get("generator", 5))
  if target_generator != source_generator:
    parser.error("source and target generators differ")

  atoms, names, old_states = _transition_atoms(
    target_exponent, target_generator, source_labels
  )
  ordered_targets = np.asarray(
    [target_labels[z] for z in range(1 << (target_exponent - 2))],
    dtype=np.int8,
  )
  print(
    f"r={source_exponent} -> r={target_exponent}; "
    f"{source_auxiliaries} -> {target_auxiliaries} auxiliaries"
  )
  for auxiliary in range(target_auxiliaries):
    target = ordered_targets[:, auxiliary]
    formula = _minimum_quadratic_expression(
      atoms, target, names, args.timeout
    )
    print(f"  target a{auxiliary}: {_format(formula)}")
    if auxiliary < source_auxiliaries:
      delta = target ^ old_states[:, auxiliary]
      delta_formula = _minimum_quadratic_expression(
        atoms, delta, names, args.timeout
      )
      print(f"    delta from old_a{auxiliary}: {_format(delta_formula)}")


if __name__ == "__main__":
  main()
