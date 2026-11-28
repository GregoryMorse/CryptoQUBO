#!/usr/bin/env python3
"""Solve bounded QUBO coefficients plus free auxiliary state on a fixed chart."""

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
  parser.add_argument("--coefficient-bound", type=int, default=2)
  parser.add_argument("--timeout", type=float, default=600.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--seed", type=int, default=20260812)
  parser.add_argument(
    "--selector-formulation", choices=("indicator", "big-m"),
    default="indicator",
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  source = json.loads(args.input.read_text(encoding="utf-8"))
  problem = ExistentialModularMultiplicationProblem(
    int(source["modulus"]), int(source.get("target", 1)),
    tuple(map(int, source["left_basis"])),
    tuple(map(int, source["right_basis"])),
  )
  source_coefficients = tuple(map(int, source["coefficients"]))
  codebook = {}
  for semantic, rows in problem.semantic_groups().items():
    zeros = [
      row for row in rows
      if qubo_energy(source_coefficients, row, ()) == 0
    ]
    if not zeros:
      raise ValueError(f"source misses semantic fiber {semantic}")
    codebook[semantic] = min(zeros, key=lambda row: (sum(row), row))

  import gurobipy as gp
  from gurobipy import GRB

  total_variables = problem.n + 1
  feature_count = total_variables * (total_variables + 1) // 2 + 1
  model = gp.Model("fixed_transversal_free_auxiliary")
  model.Params.OutputFlag = 0
  model.Params.Threads = args.threads
  model.Params.TimeLimit = args.timeout
  model.Params.Seed = args.seed
  model.Params.Presolve = 2
  model.Params.MIPFocus = 1
  model.Params.IntegralityFocus = 1
  model.Params.Symmetry = 2
  model.Params.SolutionLimit = 1
  q = model.addVars(
    feature_count, lb=-args.coefficient_bound,
    ub=args.coefficient_bound, vtype=GRB.INTEGER, name="q",
  )
  q_variables = [q[index] for index in range(feature_count)]
  state = {
    semantic: model.addVar(vtype=GRB.BINARY, name=f"state_{semantic[0]}")
    for semantic in sorted(codebook)
  }
  big_m = args.coefficient_bound * feature_count + 1
  selected_energy = {}
  for original in itertools.product((0, 1), repeat=problem.n):
    semantic = problem.residues(original)
    valid = semantic in codebook
    for auxiliary in ((0,), (1,)):
      feature = _features(original, auxiliary)
      energy = gp.LinExpr(feature, q_variables)
      model.addConstr(energy >= (0 if valid else 1))
      if valid and original == codebook[semantic]:
        selected_energy[semantic, auxiliary[0]] = energy

  for semantic in sorted(codebook):
    zero = selected_energy[semantic, 0]
    one = selected_energy[semantic, 1]
    if args.selector_formulation == "indicator":
      model.addGenConstrIndicator(state[semantic], False, zero == 0)
      model.addGenConstrIndicator(state[semantic], True, one == 0)
    else:
      model.addConstr(zero <= big_m * state[semantic])
      model.addConstr(one <= big_m * (1 - state[semantic]))
  model.setObjective(0.0)

  started = time.monotonic()
  model.optimize()
  elapsed = time.monotonic() - started
  coefficients = None
  witnesses = []
  if model.SolCount:
    coefficients = [int(round(q[index].X)) for index in range(feature_count)]
    for semantic in sorted(codebook):
      auxiliary = (int(round(state[semantic].X)),)
      witnesses.append((semantic, codebook[semantic], auxiliary))

    # Independent exhaustive semantic audit.
    for original in itertools.product((0, 1), repeat=problem.n):
      valid = problem.residues(original) in codebook
      for auxiliary in ((0,), (1,)):
        energy = qubo_energy(coefficients, original, auxiliary)
        if energy < (0 if valid else 1):
          raise AssertionError("candidate violates the global energy gap")
    for semantic, original, auxiliary in witnesses:
      if qubo_energy(coefficients, original, auxiliary) != 0:
        raise AssertionError(f"candidate misses semantic {semantic}")

  status = (
    "sat" if coefficients is not None else
    "unsat" if model.Status == GRB.INFEASIBLE else
    "unknown"
  )
  payload = {
    "method": "fixed-original-transversal-free-one-auxiliary-state",
    "status": status,
    "solver_status": int(model.Status),
    "source": str(args.input),
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "radix_variables": problem.n,
    "auxiliary_count": 1,
    "total_variables": total_variables,
    "coefficient_bound": args.coefficient_bound,
    "selector_formulation": args.selector_formulation,
    "max_abs_coefficient": (
      max(map(abs, coefficients)) if coefficients is not None else None
    ),
    "nonzero": (
      sum(value != 0 for value in coefficients)
      if coefficients is not None else None
    ),
    "l1": sum(map(abs, coefficients)) if coefficients is not None else None,
    "coefficients": coefficients,
    "zero_witnesses": [
      {
        "semantic": list(semantic),
        "original": list(original),
        "auxiliary": list(auxiliary),
      }
      for semantic, original, auxiliary in witnesses
    ],
    "verified": coefficients is not None,
    "elapsed_seconds": elapsed,
  }
  model.dispose()
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
