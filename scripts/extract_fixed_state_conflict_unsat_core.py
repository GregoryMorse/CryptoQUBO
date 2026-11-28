#!/usr/bin/env python3
"""Extract a small exact-conflict core excluding a fixed partial state."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import qubo_features
from compiler.global_exposure_qubo import _lifted_bits
from scripts.extract_modular_quotient_farkas import (
  _bounded_weights,
  _encode,
  _exact_weights,
)


def _verify_exact_conflict(modulus: int, conflict: dict) -> dict:
  width = (modulus - 1).bit_length()
  input_count = 2 * width
  quotient_weights = _bounded_weights(modulus - 2)
  auxiliary_count = len(quotient_weights) + 1
  semantic_bits = _lifted_bits(input_count)
  lifted_bits = _lifted_bits(input_count + auxiliary_count)

  def values(semantic: int) -> tuple[int, int]:
    row = semantic_bits[semantic]
    return (
      sum(int(bit) << index for index, bit in enumerate(row[:width])),
      sum(int(bit) << index for index, bit in enumerate(row[width:])),
    )

  upper_rows = []
  for semantic, state in conflict["choices"]:
    semantic, state = int(semantic), int(state)
    left, right = values(semantic)
    quotient = (left * right - 1) // modulus
    q_index = 0
    for bit in _encode(quotient, quotient_weights):
      q_index = (q_index << 1) | bit
    upper_rows.append(
      (semantic << auxiliary_count) | (q_index << 1) | state
    )
  lower_rows = tuple(map(int, conflict["lower_rows"]))
  active = []
  for row in upper_rows:
    bits = tuple(map(int, lifted_bits[row]))
    active.append(("upper", row, qubo_features(bits), 1.0, 0))
  lower_rhs = []
  for row in lower_rows:
    semantic = row >> auxiliary_count
    left, right = values(semantic)
    rhs = int(
      left < modulus and right < modulus
      and left * right % modulus != 1
    )
    lower_rhs.append(rhs)
    bits = tuple(map(int, lifted_bits[row]))
    active.append(("lower", row, qubo_features(bits), -1.0, rhs))
  weights = _exact_weights(tuple(active))
  moments = [0] * len(active[0][2])
  contradiction = 0
  for weight, item in zip(weights, active):
    for column, feature in enumerate(item[2]):
      moments[column] += weight * int(feature)
    contradiction += weight * int(item[4])
  if any(moments) or contradiction >= 0:
    raise AssertionError("stored conflict failed exact Farkas verification")
  return {
    "upper_lifted_rows": tuple(upper_rows),
    "lower_lifted_rows": lower_rows,
    "weights": weights,
    "lower_rhs": tuple(lower_rhs),
    "zero_moments_verified": True,
    "contradiction_rhs": contradiction,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("conflicts", type=Path)
  parser.add_argument("fixed_state", type=Path)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  conflict_payload = json.loads(args.conflicts.read_text(encoding="utf-8"))
  state_payload = json.loads(args.fixed_state.read_text(encoding="utf-8"))
  if int(conflict_payload["modulus"]) != int(state_payload["modulus"]):
    raise ValueError("artifacts have different moduli")
  conflicts = tuple(conflict_payload["refinement_conflict_details"])
  fixed = tuple(
    (int(item["semantic_row"]), int(item["state"]))
    for item in state_payload["satisfying_state"]
    if bool(item["catalog_constrained"])
  )
  all_state_rows = {
    int(item["semantic_row"]) for item in state_payload["satisfying_state"]
  }
  semantic_rows = tuple(sorted({
    row for conflict in conflicts for row, _bit in conflict["choices"]
  } | all_state_rows))
  variable = {row: index + 1 for index, row in enumerate(semantic_rows)}
  from pysat.solvers import Solver

  solver = Solver(name="cadical195")
  try:
    for row, bit in fixed:
      solver.add_clause([variable[row] if bit else -variable[row]])
    # Match the complement-symmetry convention of the refinement engine.
    solver.add_clause([-variable[min(semantic_rows)]])
    first_selector = len(variable) + 1
    selectors = []
    for index, conflict in enumerate(conflicts):
      selector = first_selector + index
      selectors.append(selector)
      clause = [-selector]
      clause.extend(
        -variable[int(row)] if int(bit) else variable[int(row)]
        for row, bit in conflict["choices"]
      )
      solver.add_clause(clause)
    if solver.solve(assumptions=selectors):
      raise RuntimeError("the supplied fixed state is not excluded")
    raw_core = set(solver.get_core() or selectors)
    core = [selector for selector in selectors if selector in raw_core]
    changed = True
    while changed:
      changed = False
      for dropped in tuple(core):
        candidate = [selector for selector in core if selector != dropped]
        if not solver.solve(assumptions=candidate):
          core = candidate
          changed = True
          break
    indices = tuple(selector - first_selector for selector in core)
  finally:
    solver.delete()
  result = {
    "format": "cryptoqubo.fixed-state-conflict-unsat-core.v1",
    "modulus": int(conflict_payload["modulus"]),
    "conflict_source": args.conflicts.as_posix(),
    "fixed_state_source": args.fixed_state.as_posix(),
    "fixed_labels": fixed,
    "free_labels": len(state_payload["satisfying_state"]) - len(fixed),
    "excluded_completions": 1 << (
      len(state_payload["satisfying_state"]) - len(fixed)
    ),
    "core_conflict_indices": indices,
    "core_size": len(indices),
    "core_conflicts": tuple(conflicts[index] for index in indices),
    "exact_farkas_witnesses": tuple(
      _verify_exact_conflict(
        int(conflict_payload["modulus"]), conflicts[index]
      )
      for index in indices
    ),
    "deletion_minimal": True,
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(json.dumps({
    "modulus": result["modulus"],
    "fixed_labels": len(fixed),
    "free_labels": result["free_labels"],
    "excluded_completions": result["excluded_completions"],
    "core_size": result["core_size"],
    "core_indices": indices,
  }))


if __name__ == "__main__":
  main()
