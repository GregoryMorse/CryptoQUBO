#!/usr/bin/env python3
"""Test Q_target = alpha*Q_source plus new-coordinate incident terms."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  verify_existential_modular_multiplication_qubo,
)
from scripts.analyze_successive_leaf_recurrence import old_coordinate_map
from scripts.search_alternating_full_modular_qubo import (
  certificate_initial_codebook,
  flat_to_modular_coefficients,
  load_initial_certificate,
  parse_basis,
  primitive_integer_coefficients,
  truth_table,
)


def embedded_source_vector(source, target_problem):
  source_n = len(source["left_basis"]) + len(source["right_basis"])
  target = {
    "left_basis": list(target_problem.left_basis),
    "right_basis": list(target_problem.right_basis),
  }
  old, new = old_coordinate_map(source, target)
  source_coefficients = tuple(map(int, source["coefficients"]))
  source_linear = source_coefficients[:source_n]
  source_pairs = {}
  cursor = source_n
  for first in range(source_n):
    for second in range(first + 1, source_n):
      source_pairs[first, second] = source_coefficients[cursor]
      cursor += 1
  target_n = target_problem.n
  result = [0] * (target_n * (target_n + 1) // 2 + 1)
  for index, mapped in enumerate(old):
    result[mapped] = source_linear[index]
  cursor = target_n
  for first in range(target_n):
    for second in range(first + 1, target_n):
      if first in old and second in old:
        source_first = old.index(first)
        source_second = old.index(second)
        result[cursor] = source_pairs[
          min(source_first, source_second), max(source_first, source_second)
        ]
      cursor += 1
  result[-1] = source_coefficients[-1]
  return np.asarray(result, dtype=np.float64), old, new


def incident_columns(variable_count: int, new_coordinates):
  new = set(map(int, new_coordinates))
  columns = [index for index in range(variable_count) if index in new]
  cursor = variable_count
  for first in range(variable_count):
    for second in range(first + 1, variable_count):
      if first in new or second in new:
        columns.append(cursor)
      cursor += 1
  return tuple(columns)


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("source", type=Path)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--left-basis", type=parse_basis, required=True)
  parser.add_argument("--right-basis", type=parse_basis, required=True)
  parser.add_argument("--timeout", type=float, default=300)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  import gurobipy as gp
  from gurobipy import GRB

  source = load_initial_certificate(args.source)
  if int(source.get("auxiliary_bits", source.get("auxiliary_count", 0))):
    raise ValueError("scaled-core probe currently requires a zero-aux source")
  problem = ExistentialModularMultiplicationProblem(
    args.modulus, 1, args.left_basis, args.right_basis,
  )
  bits, features, margins, _semantics, groups = truth_table(problem)
  selected = certificate_initial_codebook(problem, bits, groups, source)
  if selected is None:
    raise ValueError("source certificate cannot project to target radices")
  embedded, old, new = embedded_source_vector(source, problem)
  base_energy = features @ embedded
  columns = incident_columns(problem.n, new)
  incident = features[:, columns].astype(float)

  model = gp.Model("scaled_core_leaf_lift")
  model.Params.OutputFlag = 0
  model.Params.Threads = args.threads
  model.Params.TimeLimit = args.timeout
  alpha = model.addVar(lb=0.0, name="source_scale")
  correction = model.addMVar(len(columns), lb=-GRB.INFINITY, name="incident")
  model.addMConstr(
    np.column_stack((base_energy, incident)),
    gp.MVar.fromlist([alpha] + correction.tolist()),
    GRB.GREATER_EQUAL, margins.astype(float), name="global",
  )
  selected_array = np.asarray(selected, dtype=np.int64)
  model.addMConstr(
    np.column_stack((base_energy[selected_array], incident[selected_array])),
    gp.MVar.fromlist([alpha] + correction.tolist()),
    GRB.EQUAL, np.zeros(len(selected)), name="selected_zero",
  )
  absolute = model.addMVar(len(columns), lb=0.0)
  model.addConstr(absolute >= correction)
  model.addConstr(absolute >= -correction)
  model.setObjective(absolute.sum(), GRB.MINIMIZE)
  started = time.monotonic()
  model.optimize()
  status = "sat" if model.SolCount else (
    "unsat" if model.Status == GRB.INFEASIBLE else "unknown"
  )
  exact = ()
  witnesses = ()
  message = status
  scale = None
  if model.SolCount:
    scale = float(alpha.X)
    flat = embedded * scale
    flat[list(columns)] += correction.X
    flat = primitive_integer_coefficients(flat)
    candidate = flat_to_modular_coefficients(flat, problem.n, 0)
    verified, message, witnesses = (
      verify_existential_modular_multiplication_qubo(problem, candidate, 0)
    )
    if verified:
      exact = candidate
    else:
      status = "rational_reconstruction_failure"
  model.dispose()
  payload = {
    "method": "scaled-source-core-plus-new-coordinate-incidence",
    "status": status, "message": message,
    "modulus": problem.modulus, "target": 1,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "auxiliary_bits": 0,
    "source": str(args.source), "source_scale": scale,
    "old_coordinates": old, "new_coordinates": new,
    "incident_feature_columns": list(columns),
    "coefficients": list(exact), "zero_witnesses": witnesses,
    "elapsed_seconds": time.monotonic() - started,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({"status": status, "scale": scale,
                    "seconds": payload["elapsed_seconds"]}, indent=2))


if __name__ == "__main__":
  main()
