#!/usr/bin/env python3
"""Lexicographically polish a verified fixed-transversal auxiliary QUBO."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  _features,
  qubo_energy,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("input", type=Path)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  source = json.loads(args.input.read_text(encoding="utf-8"))
  problem = ExistentialModularMultiplicationProblem(
    int(source["modulus"]), int(source.get("target", 1)),
    tuple(map(int, source["left_basis"])),
    tuple(map(int, source["right_basis"])),
  )
  auxiliary_count = int(source["auxiliary_count"])
  if auxiliary_count != 1:
    raise ValueError("this polisher currently expects one auxiliary")
  initial = tuple(map(int, source["coefficients"]))
  witnesses = [
    (
      tuple(map(int, row["semantic"])),
      tuple(map(int, row["original"])),
      tuple(map(int, row["auxiliary"])),
    )
    for row in source["zero_witnesses"]
  ]

  import gurobipy as gp
  from gurobipy import GRB

  feature_count = len(initial)
  model = gp.Model("polish_fixed_transversal_auxiliary")
  model.Params.OutputFlag = 0
  model.Params.Threads = args.threads
  model.Params.Presolve = 2
  model.Params.Seed = 20260812
  q = model.addVars(feature_count, lb=-2, ub=2, vtype=GRB.INTEGER, name="q")
  qvars = [q[index] for index in range(feature_count)]
  for index, value in enumerate(initial):
    q[index].Start = value
  for original in itertools.product((0, 1), repeat=problem.n):
    valid = problem.is_valid(original)
    for auxiliary in ((0,), (1,)):
      model.addConstr(
        gp.LinExpr(_features(original, auxiliary), qvars)
        >= (0 if valid else 1)
      )
  for _semantic, original, auxiliary in witnesses:
    model.addConstr(gp.LinExpr(_features(original, auxiliary), qvars) == 0)

  support = model.addVars(feature_count, vtype=GRB.BINARY, name="support")
  for index in range(feature_count):
    model.addConstr(q[index] <= 2 * support[index])
    model.addConstr(q[index] >= -2 * support[index])
  started = time.monotonic()
  model.Params.TimeLimit = args.timeout
  model.setObjective(gp.quicksum(support.values()), GRB.MINIMIZE)
  model.optimize()
  best = list(initial)
  support_optimal = model.Status == GRB.OPTIMAL
  if model.SolCount:
    best = [int(round(q[index].X)) for index in range(feature_count)]

  best_support = sum(value != 0 for value in best)
  model.addConstr(gp.quicksum(support.values()) <= best_support)
  absolute = model.addVars(feature_count, lb=0, ub=2, name="absolute")
  for index in range(feature_count):
    model.addConstr(absolute[index] >= q[index])
    model.addConstr(absolute[index] >= -q[index])
    q[index].Start = best[index]
  model.Params.TimeLimit = args.timeout
  model.setObjective(gp.quicksum(absolute.values()), GRB.MINIMIZE)
  model.optimize()
  l1_optimal = model.Status == GRB.OPTIMAL
  if model.SolCount:
    candidate = [int(round(q[index].X)) for index in range(feature_count)]
    if (sum(value != 0 for value in candidate), sum(map(abs, candidate))) <= (
        sum(value != 0 for value in best), sum(map(abs, best))
    ):
      best = candidate
  model.dispose()

  # Independent exhaustive verification.
  covered = set()
  for original in itertools.product((0, 1), repeat=problem.n):
    valid = problem.is_valid(original)
    for auxiliary in ((0,), (1,)):
      energy = qubo_energy(best, original, auxiliary)
      if energy < (0 if valid else 1):
        raise AssertionError("polished candidate violates the energy gap")
      if valid and energy == 0:
        covered.add(problem.residues(original))
  if covered != set(problem.semantic_groups()):
    raise AssertionError("polished candidate loses semantic coverage")

  payload = {
    **source,
    "method": "fixed-transversal-auxiliary-maxq2-nnz-l1-polish",
    "source": str(args.input),
    "original_nonzero": sum(value != 0 for value in initial),
    "original_l1": sum(map(abs, initial)),
    "max_abs_coefficient": max(map(abs, best)),
    "nonzero": sum(value != 0 for value in best),
    "l1": sum(map(abs, best)),
    "coefficients": best,
    "support_optimal": support_optimal,
    "l1_optimal": l1_optimal,
    "verified": True,
    "polish_elapsed_seconds": time.monotonic() - started,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
