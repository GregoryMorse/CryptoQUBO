#!/usr/bin/env python3
"""Enumerate sparse modular quotient circuits and solve their joint state CSP.

Each accepted ray is an exact balanced unit-weight signed circuit.  Rather
than learning only the currently selected state coloring, the script derives
all one-bit colorings for which lower-row state choices restore the circuit's
degree-two moments.  Selector-guarded SAT clauses make an UNSAT core a short,
independently checkable collection of jointly incompatible circuits.
"""

from __future__ import annotations

import argparse
from hashlib import sha256
import itertools
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import _lifted_bits
from compiler.refinement_cegar_qubo import (
  _basic_exact_farkas_support,
  _exact_farkas_support,
)
from scripts.extract_modular_quotient_farkas import (
  _bounded_weights,
  _encode,
  _exact_weights,
  _feature_matrix,
)
from scripts.scan_inverse_three_cycle_circuits import _canonical_predicate


def _state_constraint(
  upper_bits: tuple[tuple[int, ...], ...],
  lower_bits: tuple[tuple[int, ...], ...],
) -> tuple[tuple[int, int], ...]:
  """Return every forbidden upper mask and one matching lower mask."""
  def selected_moment(rows, mask: int) -> tuple[int, ...]:
    return (mask.bit_count(),) + tuple(
      sum(row[column] for index, row in enumerate(rows) if (mask >> index) & 1)
      for column in range(len(rows[0]))
    )

  lower_moments = {}
  for mask in range(1 << len(lower_bits)):
    lower_moments.setdefault(selected_moment(lower_bits, mask), mask)
  return tuple(
    (mask, lower_moments[moment])
    for mask in range(1 << len(upper_bits))
    for moment in (selected_moment(upper_bits, mask),)
    if moment in lower_moments
  )


def _make_solver():
  from pysat.solvers import Solver

  for name in ("cadical195", "cadical153", "glucose42"):
    try:
      return Solver(name=name), name
    except Exception:
      pass
  raise RuntimeError("no supported SAT backend is installed")


def enumerate_intersection(
  modulus: int,
  *,
  trials: int,
  threads: int,
  seed: int,
  stop_on_unsat: bool = True,
) -> dict:
  import gurobipy as gp
  from gurobipy import GRB
  from scipy import sparse

  width = (modulus - 1).bit_length()
  quotient_weights = _bounded_weights(modulus - 2)
  auxiliary_count = len(quotient_weights)
  input_count = 2 * width
  variable_count = input_count + auxiliary_count
  bits = _lifted_bits(variable_count)
  features = _feature_matrix(bits)
  coefficient_count = features.shape[1]
  semantic_bits = bits[::1 << auxiliary_count, :input_count]
  powers = np.asarray(tuple(1 << bit for bit in range(width)), dtype=np.int64)
  left = semantic_bits[:, :width] @ powers
  right = semantic_bits[:, width:] @ powers
  care = (left < modulus) & (right < modulus)
  predicate = care & (left * right % modulus == 1)
  false_lifted = np.repeat(care & ~predicate, 1 << auxiliary_count)
  lower_rhs = false_lifted.astype(np.float64)
  witness_rows = []
  semantic_true_rows = []
  for semantic_row in np.flatnonzero(predicate):
    quotient = (int(left[semantic_row]) * int(right[semantic_row]) - 1) // modulus
    encoded = _encode(quotient, quotient_weights)
    auxiliary = sum(bit << (auxiliary_count - 1 - index)
                    for index, bit in enumerate(encoded))
    witness_rows.append((int(semantic_row) << auxiliary_count) | auxiliary)
    semantic_true_rows.append(int(semantic_row))
  witness_rows = np.asarray(witness_rows, dtype=np.int64)
  semantic_true_rows = tuple(semantic_true_rows)
  semantic_position = {
    row: index for index, row in enumerate(semantic_true_rows)
  }
  witness_to_semantic = {
    int(lifted): semantic for lifted, semantic
    in zip(witness_rows, semantic_true_rows)
  }

  lower_count = features.shape[0]
  upper_count = len(witness_rows)
  model = gp.Model("modular-quotient-circuit-enumerator")
  model.Params.OutputFlag = 0
  model.Params.Threads = int(threads)
  model.Params.Method = 0
  magnitudes = model.addMVar(lower_count + upper_count, lb=0.0, name="ray")
  balance = sparse.hstack((
    -sparse.csr_matrix(features.astype(np.float64)).T,
    sparse.csr_matrix(features[witness_rows].astype(np.float64)).T,
  ), format="csr")
  model.addMConstr(
    balance, magnitudes, GRB.EQUAL,
    np.zeros(coefficient_count, dtype=np.float64),
  )
  normalization = np.zeros(lower_count + upper_count, dtype=np.float64)
  normalization[:lower_count] = lower_rhs
  model.addConstr(normalization @ magnitudes == 1.0)

  solver, solver_name = _make_solver()
  label_variable = {
    row: index + 1 for index, row in enumerate(semantic_true_rows)
  }
  # Every balanced circuit predicate is complement-closed.
  solver.add_clause([-label_variable[semantic_true_rows[0]]])
  next_variable = len(label_variable) + 1
  selectors: list[int] = []
  circuits: list[dict] = []
  seen_supports = set()
  seen_constraints = set()
  rng = np.random.default_rng(seed)
  started = perf_counter()
  sat_status = "sat"
  unsat_core: tuple[int, ...] = ()
  try:
    for trial in range(trials):
      # Wide log-normal costs visit substantially different extreme rays while
      # retaining the L1 pressure toward sparse supports.
      costs = rng.lognormal(0.0, 1.25, lower_count + upper_count)
      model.setObjective(costs @ magnitudes, GRB.MINIMIZE)
      model.optimize()
      if model.Status != GRB.OPTIMAL:
        continue
      ray = np.asarray(magnitudes.X, dtype=np.float64)
      active = []
      for row in np.flatnonzero(ray[:lower_count] > 1e-8):
        row = int(row)
        active.append((
          "lower", row, tuple(map(int, features[row])), -float(ray[row]),
          int(lower_rhs[row]),
        ))
      for index in np.flatnonzero(ray[lower_count:] > 1e-8):
        index = int(index)
        row = int(witness_rows[index])
        active.append((
          "upper", row, tuple(map(int, features[row])),
          float(ray[lower_count + index]), 0,
        ))
      support = _exact_farkas_support(active, coefficient_count)
      if support is None:
        support = _basic_exact_farkas_support(active, coefficient_count)
      if support is None:
        continue
      upper_set, lower_set = support
      reduced = tuple(
        item for item in active
        if (item[0] == "upper" and item[1] in upper_set)
        or (item[0] == "lower" and item[1] in lower_set)
      )
      try:
        weights = _exact_weights(reduced)
      except RuntimeError:
        continue
      if any(abs(weight) != 1 for weight in weights):
        continue
      upper_rows = tuple(
        row for weight, (kind, row, *_rest) in zip(weights, reduced)
        if kind == "upper" and weight == 1
      )
      lower_rows = tuple(
        row for weight, (kind, row, *_rest) in zip(weights, reduced)
        if kind == "lower" and weight == -1
      )
      if len(upper_rows) != len(lower_rows) or not upper_rows:
        continue
      support_key = (tuple(sorted(upper_rows)), tuple(sorted(lower_rows)))
      if support_key in seen_supports:
        continue
      seen_supports.add(support_key)
      upper_base = tuple(tuple(map(int, bits[row])) for row in upper_rows)
      lower_base = tuple(tuple(map(int, bits[row])) for row in lower_rows)
      forbidden = _state_constraint(upper_base, lower_base)
      if not forbidden:
        continue
      upper_semantic = tuple(witness_to_semantic[row] for row in upper_rows)
      constraint_key = (
        tuple(sorted(upper_semantic)),
        tuple(sorted(mask for mask, _lower_mask in forbidden)),
      )
      if constraint_key in seen_constraints:
        continue
      seen_constraints.add(constraint_key)
      selector = next_variable
      next_variable += 1
      selectors.append(selector)
      for mask, _lower_mask in forbidden:
        clause = [-selector]
        clause.extend(
          -label_variable[row] if (mask >> index) & 1
          else label_variable[row]
          for index, row in enumerate(upper_semantic)
        )
        solver.add_clause(clause)
      canonical = _canonical_predicate(
        tuple(mask for mask, _lower_mask in forbidden), len(upper_rows)
      ) if len(upper_rows) <= 8 else ()
      decoded_upper = []
      for row in upper_rows:
        semantic = witness_to_semantic[row]
        decoded_upper.append({
          "semantic_row": semantic,
          "x": int(left[semantic]),
          "y": int(right[semantic]),
          "lifted_row": row,
        })
      circuits.append({
        "trial": trial,
        "support_rows": len(upper_rows) + len(lower_rows),
        "upper_rows": decoded_upper,
        "lower_lifted_rows": lower_rows,
        "forbidden_count": len(forbidden),
        "forbidden_constraints": tuple(
          {"upper_mask": mask, "matching_lower_mask": lower_mask}
          for mask, lower_mask in forbidden
        ),
        "predicate_canonical": canonical,
        "predicate_sha256": (
          sha256(bytes(canonical)).hexdigest() if canonical else None
        ),
      })
      assumptions = selectors[:]
      if not solver.solve(assumptions=assumptions):
        sat_status = "unsat"
        raw_core = set(solver.get_core() or assumptions)
        core = [selector for selector in assumptions if selector in raw_core]
        # Deletion-minimize the selector core; the clauses remain guarded.
        changed = True
        while changed:
          changed = False
          for selector_to_drop in tuple(core):
            candidate = [value for value in core if value != selector_to_drop]
            if not solver.solve(assumptions=candidate):
              core = candidate
              changed = True
              break
        unsat_core = tuple(selectors.index(value) for value in core)
        if stop_on_unsat:
          break
      if (trial + 1) % 16 == 0:
        print(json.dumps({
          "trial": trial + 1,
          "circuits": len(circuits),
          "status": sat_status,
          "elapsed": perf_counter() - started,
        }), flush=True)
  finally:
    solver.delete()
    model.dispose()
  return {
    "format": "cryptoqubo.modular-circuit-intersection.v1",
    "modulus": modulus,
    "residue_bits": width,
    "quotient_weights": quotient_weights,
    "ray_trials": trials,
    "sat_solver": solver_name,
    "circuits": circuits,
    "distinct_circuits": len(circuits),
    "intersection_status": sat_status,
    "unsat_core_circuit_indices": unsat_core,
    "elapsed": perf_counter() - started,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--trials", type=int, default=128)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--seed", type=int, default=31_031)
  parser.add_argument("--keep-going", action="store_true")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  result = enumerate_intersection(
    int(args.modulus), trials=int(args.trials), threads=int(args.threads),
    seed=int(args.seed), stop_on_unsat=not args.keep_going,
  )
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(json.dumps({
    "modulus": result["modulus"],
    "circuits": result["distinct_circuits"],
    "intersection_status": result["intersection_status"],
    "unsat_core": result["unsat_core_circuit_indices"],
    "elapsed": result["elapsed"],
  }), flush=True)


if __name__ == "__main__":
  main()
