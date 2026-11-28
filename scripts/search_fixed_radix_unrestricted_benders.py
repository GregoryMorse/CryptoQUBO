#!/usr/bin/env python3
"""Feasibility-first logic-Benders search for one fixed modular radix pair.

The master selects one raw Boolean representative for every semantic inverse
fiber.  The continuous theory problem is solved by truth-row constraint
generation with unrestricted coefficients.  An infeasible theory problem
returns an IIS over selected representatives, producing a sound master cut.
Only a globally separated chart is rationalized and exhaustively verified.
"""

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
from scripts.search_alternating_full_modular_qubo import (
  active_face_integer_coefficients,
  flat_to_modular_coefficients,
  primitive_integer_coefficients,
  truth_table,
)


def parse_basis(text: str) -> tuple[int, ...]:
  values = tuple(int(value) for value in text.split(",") if value)
  if not values:
    raise argparse.ArgumentTypeError("basis must be nonempty")
  return values


def atomic_json(path: Path, payload) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def chosen_rows(groups, choose) -> tuple[int, ...]:
  return tuple(
    int(max(map(int, group), key=lambda row: choose[row].X))
    for group in groups
  )


def theory_oracle(
    env, features, margins, selected, active_rows, *, deadline: float,
    separation_batch: int,
):
  """Return SAT coefficients, an IIS core, or an honest unknown status."""
  import gurobipy as gp
  from gurobipy import GRB

  rounds = 0
  while time.monotonic() < deadline:
    model = gp.Model(env=env)
    model.Params.OutputFlag = 0
    model.Params.Threads = 1
    model.Params.Presolve = 2
    model.Params.NumericFocus = 3
    model.Params.FeasibilityTol = 1e-9
    model.Params.TimeLimit = max(0.01, deadline - time.monotonic())
    q = model.addMVar(
      features.shape[1], lb=-GRB.INFINITY, ub=GRB.INFINITY,
      vtype=GRB.CONTINUOUS, name="q",
    )
    violation = model.addVar(lb=0.0, name="violation")
    rows = np.asarray(sorted(active_rows), dtype=np.int64)
    model.addConstr(features[rows].astype(float) @ q + violation >= margins[rows])
    equalities = {
      int(row): model.addConstr(features[int(row)] @ q == 0.0)
      for row in selected
    }
    model.setObjective(violation, GRB.MINIMIZE)
    try:
      model.optimize()
      rounds += 1
      if not model.SolCount:
        return {"status": "unknown", "rounds": rounds}, None
      minimum_violation = float(violation.X)
      if minimum_violation > 1e-8:
        # Fix violation to zero and project the resulting IIS onto the chosen
        # representative equalities.  Permanent row constraints need not
        # appear in the master cut because they are common to every chart.
        violation.UB = 0.0
        model.setObjective(0.0, GRB.MINIMIZE)
        model.Params.DualReductions = 0
        model.Params.InfUnbdInfo = 1
        model.optimize()
        if model.Status != GRB.INFEASIBLE:
          return {"status": "unknown", "rounds": rounds}, None
        model.computeIIS()
        core = tuple(sorted(
          row for row, constraint in equalities.items()
          if constraint.IISConstr
        ))
        if not core:
          raise RuntimeError("the permanent separator constraints became infeasible")
        return {
          "status": "infeasible", "rounds": rounds,
          "minimum_violation": minimum_violation,
          "active_rows": len(active_rows), "core_size": len(core),
        }, core

      values = np.asarray(q.X, dtype=np.float64)
    finally:
      model.dispose()

    gaps = margins - features @ values
    violated = np.flatnonzero(gaps > 1e-7)
    if not len(violated):
      for exact in (
        active_face_integer_coefficients(values, features, margins, selected),
        primitive_integer_coefficients(values),
      ):
        if exact is not None and np.max(
          margins - features @ np.asarray(exact, dtype=np.int64)
        ) <= 0:
          return {
            "status": "sat", "rounds": rounds,
            "active_rows": len(active_rows),
          }, tuple(map(int, exact))
      return {"status": "exactification_failed", "rounds": rounds}, None
    ranked = sorted(map(int, violated), key=lambda row: gaps[row], reverse=True)
    active_rows.update(ranked[:separation_batch])
  return {"status": "timeout", "rounds": rounds}, None


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--left-basis", type=parse_basis, required=True)
  parser.add_argument("--right-basis", type=parse_basis, required=True)
  parser.add_argument("--wall-time", type=float, default=900.0)
  parser.add_argument("--oracle-time", type=float, default=60.0)
  parser.add_argument("--initial-rows", type=int, default=4096)
  parser.add_argument("--separation-batch", type=int, default=8192)
  parser.add_argument("--max-iterations", type=int, default=100000)
  parser.add_argument("--seed", type=int, default=512019)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  problem = ExistentialModularMultiplicationProblem(
    args.modulus, 1, args.left_basis, args.right_basis, _coverage_proved=True,
  )
  bits, features, margins, _semantics, groups = truth_table(problem)
  row_count = len(features)
  stride = max(1, row_count // min(args.initial_rows, row_count))
  active_rows = set(range(0, row_count, stride))
  active_rows.update(int(row) for group in groups for row in group)

  import gurobipy as gp
  from gurobipy import GRB

  env = gp.Env(empty=True)
  env.setParam("OutputFlag", 0)
  env.setParam("Threads", 1)
  env.start()
  master = gp.Model(env=env)
  master.Params.OutputFlag = 0
  master.Params.Threads = 1
  master.Params.Presolve = 2
  master.Params.Seed = args.seed
  all_valid = sorted({int(row) for group in groups for row in group})
  choose = master.addVars(all_valid, vtype=GRB.BINARY, name="choose")
  for index, group in enumerate(groups):
    master.addConstr(
      gp.quicksum(choose[int(row)] for row in group) == 1,
      name=f"fiber_{index}",
    )
  master.setObjective(
    gp.quicksum(((row * 2654435761) & 0xffff) * choose[row] for row in all_valid),
    GRB.MINIMIZE,
  )

  started = time.monotonic()
  cuts = []
  certificate = None
  status = "unknown"
  iteration = 0
  try:
    for iteration in range(1, args.max_iterations + 1):
      remaining = args.wall_time - (time.monotonic() - started)
      if remaining <= 0:
        status = "timeout"
        break
      master.Params.TimeLimit = remaining
      master.optimize()
      if master.Status == GRB.INFEASIBLE:
        status = "unsat"
        break
      if not master.SolCount:
        status = "master_unknown"
        break
      selected = chosen_rows(groups, choose)
      report, result = theory_oracle(
        env, features, margins, selected, active_rows,
        deadline=min(
          started + args.wall_time,
          time.monotonic() + args.oracle_time,
        ),
        separation_batch=args.separation_batch,
      )
      if report["status"] == "sat":
        flat = result
        coefficients = flat_to_modular_coefficients(flat, problem.n, 0)
        verified, message, witnesses = (
          verify_existential_modular_multiplication_qubo(
            problem, coefficients, 0,
          )
        )
        if not verified:
          raise AssertionError(message)
        certificate = {
          "status": "sat", "modulus": args.modulus, "target": 1,
          "left_basis": list(args.left_basis),
          "right_basis": list(args.right_basis), "auxiliary_bits": 0,
          "selected_rows": list(selected), "coefficients": list(coefficients),
          "zero_witnesses": witnesses,
          "max_abs_coefficient": max(map(abs, coefficients), default=0),
          "nnz": sum(value != 0 for value in coefficients),
          "l1": sum(map(abs, coefficients)),
        }
        status = "sat"
        break
      if report["status"] == "infeasible":
        core = result
        master.addConstr(
          gp.quicksum(choose[row] for row in core) <= len(core) - 1,
          name=f"iis_cut_{iteration}",
        )
        cuts.append(len(core))
      else:
        status = report["status"]
        break
      if iteration <= 10 or iteration % 25 == 0:
        print(
          f"iteration={iteration} core={len(core)} active={len(active_rows)}",
          flush=True,
        )
  finally:
    master.dispose()
    env.dispose()

  payload = {
    "format": "cryptoqubo.fixed-radix-unrestricted-benders.v1",
    "status": status, "modulus": args.modulus, "target": 1,
    "left_basis": list(args.left_basis), "right_basis": list(args.right_basis),
    "iterations": iteration, "cuts": len(cuts),
    "minimum_core_size": min(cuts) if cuts else None,
    "maximum_core_size": max(cuts) if cuts else None,
    "active_rows": len(active_rows),
    "elapsed_seconds": time.monotonic() - started,
    "certificate": certificate,
  }
  atomic_json(args.output, payload)
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
