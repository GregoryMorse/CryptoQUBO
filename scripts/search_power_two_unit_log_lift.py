#!/usr/bin/env python3
"""Test a one-auxiliary compositional lift of an exact unit-log QUBO.

The candidate next-bit correction only needs to be nonnegative and exact on
the complete zero manifold of the base QUBO.  Away from that manifold a
sufficient multiple of the nonnegative base QUBO can dominate the correction.
This is much smaller than searching the complete lifted truth table.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_power_two_unit_log_qubo import _features, _graph


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("certificate", type=Path)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--timeout", type=float, default=3600)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=16)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  payload = json.loads(args.certificate.read_text(encoding="utf-8"))
  base = next(
    attempt for attempt in payload["attempts"]
    if attempt.get("status") == "sat"
  )
  base_exponent = int(base["exponent"])
  target_exponent = base_exponent + 1
  base_width = base_exponent - 2
  target_width = target_exponent - 2
  base_auxiliaries = int(base["auxiliary_variables"])
  base_coefficients = tuple(int(value) for value in base["coefficients"])

  base_zero_states = []
  for original in itertools.product((0, 1), repeat=2 * base_width):
    for auxiliary in itertools.product(
        (0, 1), repeat=base_auxiliaries
    ):
      state = original + auxiliary
      if sum(
          coefficient * feature
          for coefficient, feature in zip(
            base_coefficients, _features(state)
          )
      ) == 0:
        base_zero_states.append(state)

  target_graph = _graph(target_exponent)
  target_graph_set = set(target_graph)
  rows = []
  for state in base_zero_states:
    z_lower = state[:base_width]
    e_lower = state[base_width:2 * base_width]
    old_auxiliary = state[2 * base_width:]
    for z_high, e_high, new_auxiliary in itertools.product(
        (0, 1), repeat=3
    ):
      original = (
        z_lower + (z_high,) + e_lower + (e_high,)
      )
      rows.append((original, old_auxiliary + (new_auxiliary,)))
  features = tuple(
    _features(original + auxiliary)
    for original, auxiliary in rows
  )
  feature_count = len(features[0])
  valid_rows = tuple(
    row for row, (original, _auxiliary) in enumerate(rows)
    if original in target_graph_set
  )
  selectors = {
    row: offset for offset, row in enumerate(valid_rows)
  }
  rows_by_original = {original: [] for original in target_graph}
  for row in valid_rows:
    rows_by_original[rows[row][0]].append(row)

  import gurobipy as gp

  model = gp.Model("power_two_unit_log_compositional_lift")
  model.Params.TimeLimit = args.timeout
  model.Params.Threads = args.threads
  model.Params.MIPFocus = 1
  model.Params.Heuristics = 0.5
  model.Params.SoftMemLimit = args.soft_memory_limit_gb
  coefficients = model.addMVar(
    feature_count,
    lb=-gp.GRB.INFINITY,
    ub=gp.GRB.INFINITY,
    vtype=gp.GRB.CONTINUOUS,
    name="coefficient",
  )
  selection = model.addMVar(
    len(selectors),
    vtype=gp.GRB.BINARY,
    name="selection",
  )
  for row, (original, _auxiliary) in enumerate(rows):
    energy = (
      np.asarray(features[row], dtype=float) @ coefficients
    )
    model.addConstr(
      energy >= (0 if original in target_graph_set else 1)
    )
    if row in selectors:
      model.addGenConstrIndicator(
        selection[selectors[row]], True, energy, gp.GRB.EQUAL, 0
      )
  for original in target_graph:
    model.addConstr(
      gp.quicksum(
        selection[selectors[row]]
        for row in rows_by_original[original]
      ) == 1
    )
  zero_original = (0,) * (2 * target_width)
  zero_row = next(
    row for row in rows_by_original[zero_original]
    if rows[row][1][-1] == 0
  )
  model.addConstr(selection[selectors[zero_row]] == 1)
  model.setObjective(0)
  started = time.perf_counter()
  model.optimize()
  result: dict[str, object] = {
    "base_exponent": base_exponent,
    "target_exponent": target_exponent,
    "base_zero_states": len(base_zero_states),
    "lift_rows": len(rows),
    "status": (
      "sat" if model.SolCount
      else "unsat" if model.Status == gp.GRB.INFEASIBLE
      else "timeout"
    ),
    "solver_status": int(model.Status),
    "seconds": time.perf_counter() - started,
  }
  if model.SolCount:
    selected = tuple(
      max(
        rows_by_original[original],
        key=lambda row: selection[selectors[row]].X,
      )
      for original in target_graph
    )
    result.update({
      "correction_coefficients": [
        float(value) for value in coefficients.X
      ],
      "selected_auxiliary_codebook": [
        list(rows[row][0] + rows[row][1]) for row in selected
      ],
    })
  print(json.dumps(result), flush=True)
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
      json.dumps(result, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
  main()
