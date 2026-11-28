#!/usr/bin/env python3
"""Exhaust a catalog state's free-label completions with one persistent LP."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import itertools
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import (
  _lifted_bits,
  synthesize_fixed_witness_qubo,
)
from compiler.refinement_cegar_qubo import (
  OneBitRefinementConflict,
  _basic_exact_farkas_support,
  _exact_farkas_support,
)
from scripts.extract_modular_quotient_farkas import (
  _bounded_weights,
  _encode,
  _feature_matrix,
)


def sweep(
  source: dict,
  *,
  threads: int,
  completion_start: int,
  maximum_completions: int | None,
  recovery_time_limit: float,
  exactify_conflicts: bool,
) -> dict:
  import gurobipy as gp
  from gurobipy import GRB
  from scipy import sparse

  modulus = int(source["modulus"])
  target = int(source.get("target", 1)) % modulus
  width = (modulus - 1).bit_length()
  quotient_weights = tuple(map(int, source.get(
    "quotient_weights", _bounded_weights(modulus - 2)
  )))
  quotient_width = len(quotient_weights)
  input_count = 2 * width
  auxiliary_count = quotient_width + 1
  variable_count = input_count + auxiliary_count
  semantic_rows = tuple(itertools.product((0, 1), repeat=input_count))

  def values(row):
    return (
      sum(bit << index for index, bit in enumerate(row[:width])),
      sum(bit << index for index, bit in enumerate(row[width:])),
    )

  predicate = np.asarray(tuple(
    left < modulus and right < modulus and left * right % modulus == target
    for row in semantic_rows for left, right in (values(row),)
  ), dtype=bool)
  care = np.asarray(tuple(
    left < modulus and right < modulus
    for row in semantic_rows for left, right in (values(row),)
  ), dtype=bool)
  true_rows = tuple(map(int, np.flatnonzero(predicate)))
  state_items = {
    int(item["semantic_row"]): (
      int(item["state"]), bool(item["catalog_constrained"])
    )
    for item in source["satisfying_state"]
  }
  if set(state_items) != set(true_rows):
    raise ValueError("source state does not cover every valid semantic row")
  fixed = {
    row: state for row, (state, constrained) in state_items.items()
    if constrained
  }
  free_rows = tuple(
    row for row, (_state, constrained) in state_items.items() if not constrained
  )
  completion_count = 1 << len(free_rows)
  start_completion = max(0, int(completion_start))
  if start_completion >= completion_count:
    raise ValueError("completion_start is outside the completion space")
  stop_completion = completion_count if maximum_completions is None else min(
    completion_count, start_completion + int(maximum_completions)
  )

  quotient_by_semantic = []
  quotient_columns = [[] for _ in quotient_weights]
  for row in semantic_rows:
    left, right = values(row)
    quotient = min(max(0, (left * right - target) // modulus), modulus - 2)
    encoded = _encode(quotient, quotient_weights)
    quotient_by_semantic.append(encoded)
    for column, bit in zip(quotient_columns, encoded):
      column.append(bit)

  bits = _lifted_bits(variable_count)
  features = _feature_matrix(bits)
  coefficient_count = features.shape[1]
  false_lifted = np.repeat(care & ~predicate, 1 << auxiliary_count)
  lower_rhs = false_lifted.astype(float)
  model = gp.Model("catalog-completion-exposure-sweep")
  model.Params.OutputFlag = 0
  model.Params.Threads = int(threads)
  if exactify_conflicts:
    model.Params.Method = 1
    model.Params.DualReductions = 0
    model.Params.InfUnbdInfo = 1
  coefficients = model.addMVar(
    coefficient_count, lb=-GRB.INFINITY, name="q"
  )
  lower = model.addMConstr(
    sparse.csr_matrix(features.astype(float)), coefficients,
    GRB.GREATER_EQUAL, lower_rhs, name="lower",
  )
  witness_lifted = {}
  upper = {}
  for semantic in true_rows:
    q_index = 0
    for bit in quotient_by_semantic[semantic]:
      q_index = (q_index << 1) | bit
    base = (semantic << auxiliary_count) | (q_index << 1)
    for state in (0, 1):
      lifted = base | state
      witness_lifted[semantic, state] = lifted
      upper[semantic, state] = model.addConstr(
        features[lifted].astype(float) @ coefficients <= GRB.INFINITY,
        name=f"upper_{semantic}_{state}",
      )
  model.setObjective(0.0)
  model.update()

  started = perf_counter()
  exact_conflicts = []
  conflict_keys = set()
  infeasible = 0
  exact_failures = 0
  lp_feasible = 0
  exact_result = None
  winning_completion = None
  tested = 0
  try:
    for completion in range(start_completion, stop_completion):
      selected = dict(fixed)
      selected.update({
        row: (completion >> index) & 1
        for index, row in enumerate(free_rows)
      })
      for semantic in true_rows:
        state = selected[semantic]
        upper[semantic, state].RHS = 0
        upper[semantic, 1 - state].RHS = GRB.INFINITY
      model.optimize()
      if model.Status == GRB.INFEASIBLE:
        infeasible += 1
        if exactify_conflicts:
          active = []
          for row, dual in enumerate(np.asarray(lower.FarkasDual).reshape(-1)):
            if abs(float(dual)) > 1e-9:
              active.append((
                "lower", row, tuple(map(int, features[row])), float(dual),
                int(lower_rhs[row]),
              ))
          for semantic in true_rows:
            state = selected[semantic]
            constraint = upper[semantic, state]
            dual = float(constraint.FarkasDual)
            if abs(dual) > 1e-9:
              row = witness_lifted[semantic, state]
              active.append((
                "upper", row, tuple(map(int, features[row])), dual, 0,
              ))
          support = _exact_farkas_support(active, coefficient_count)
          if support is None:
            support = _basic_exact_farkas_support(active, coefficient_count)
          if support is None:
            exact_failures += 1
          else:
            upper_rows, lower_rows = support
            inverse = {
              lifted: (semantic, state)
              for (semantic, state), lifted in witness_lifted.items()
            }
            choices = tuple(sorted(inverse[row] for row in upper_rows))
            if choices not in conflict_keys:
              exact_conflicts.append(OneBitRefinementConflict(
                choices, lower_rows
              ))
              conflict_keys.add(choices)
      elif model.Status in (GRB.OPTIMAL, GRB.SUBOPTIMAL):
        lp_feasible += 1
        state_column = [0] * (1 << input_count)
        for semantic, state in selected.items():
          state_column[semantic] = state
        recovered = synthesize_fixed_witness_qubo(
          predicate,
          input_count,
          tuple(quotient_columns) + (tuple(state_column),),
          time_limit=float(recovery_time_limit),
          eager_constraints=True,
          care_mask=care,
          threads=int(threads),
        )
        if recovered.status == "sat":
          exact_result = recovered
          winning_completion = completion
          break
      else:
        break
      tested += 1
      if tested % 32 == 0:
        print(json.dumps({
          "completion_start": start_completion,
          "completions_tested": tested,
          "infeasible": infeasible,
          "exact_conflicts": len(exact_conflicts),
          "exact_failures": exact_failures,
          "elapsed": perf_counter() - started,
        }), flush=True)
  finally:
    model.dispose()
  if winning_completion is not None:
    tested = winning_completion - start_completion + 1
  return {
    "format": "cryptoqubo.modular-catalog-completion-sweep.v1",
    "modulus": modulus,
    "target": target,
    "quotient_weights": quotient_weights,
    "fixed_labels": tuple((row, state) for row, state in sorted(fixed.items())),
    "free_semantic_rows": free_rows,
    "completion_space": completion_count,
    "completion_start": start_completion,
    "completion_stop": stop_completion,
    "completions_tested": tested,
    "lp_infeasible": infeasible,
    "lp_feasible": lp_feasible,
    "exact_conflict_failures": exact_failures,
    "exact_conflicts": tuple(
      {"choices": conflict.choices, "lower_rows": conflict.lower_rows}
      for conflict in exact_conflicts
    ),
    "exact_conflict_count": len(exact_conflicts),
    "conflicts_exactified": exactify_conflicts,
    "status": (
      "sat" if exact_result is not None else
      "fiber-exhausted-exact" if exactify_conflicts
      and start_completion == 0 and tested == completion_count
      and infeasible == completion_count
      and not exact_failures else
      "fiber-exhausted-numerical" if not exactify_conflicts
      and start_completion == 0 and tested == completion_count
      and infeasible == completion_count else
      "slice-exhausted-exact" if exactify_conflicts
      and tested == stop_completion - start_completion
      and infeasible == tested and not exact_failures else
      "slice-exhausted-numerical" if not exactify_conflicts
      and tested == stop_completion - start_completion
      and infeasible == tested else
      "unknown"
    ),
    "winning_completion": winning_completion,
    "result": None if exact_result is None else {
      key: value for key, value in asdict(exact_result).items()
      if key != "auxiliary_truth_columns"
    },
    "elapsed": perf_counter() - started,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("source", type=Path)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--completion-start", type=int, default=0)
  parser.add_argument("--maximum-completions", type=int)
  parser.add_argument("--recovery-time-limit", type=float, default=120.0)
  parser.add_argument("--exactify-conflicts", action="store_true")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  result = sweep(
    json.loads(args.source.read_text(encoding="utf-8")),
    threads=int(args.threads),
    completion_start=int(args.completion_start),
    maximum_completions=args.maximum_completions,
    recovery_time_limit=float(args.recovery_time_limit),
    exactify_conflicts=bool(args.exactify_conflicts),
  )
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(json.dumps({
    "modulus": result["modulus"],
    "status": result["status"],
    "tested": result["completions_tested"],
    "space": result["completion_space"],
    "infeasible": result["lp_infeasible"],
    "exact_conflicts": result["exact_conflict_count"],
    "exact_failures": result["exact_conflict_failures"],
    "elapsed": result["elapsed"],
  }))


if __name__ == "__main__":
  main()
