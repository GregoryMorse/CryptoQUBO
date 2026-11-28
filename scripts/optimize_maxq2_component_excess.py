#!/usr/bin/env python3
"""Minimize semantic zero-graph component excess for max-|Q|<=2 QUBOs."""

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

from scripts.search_joint_maxq2_radix import atomic_json, unit_residues
from scripts.search_maxq2_logic_benders import build_master
from scripts.search_maxq2_template_radix_labels import solve_template


def degree_excess(rows, left_width: int) -> int:
  from collections import Counter
  left_mask = (1 << left_width) - 1
  left = Counter(int(row) & left_mask for row in rows)
  right = Counter(int(row) >> left_width for row in rows)
  return sum(max(0, value - 1) for value in (*left.values(), *right.values()))


def run(
    modulus: int, left_width: int, right_width: int, support_size: int,
    constant: int, *, timeout: float, label_timeout: float, threads: int,
    seed: int, output: Path,
) -> dict:
  import gurobipy as gp
  from gurobipy import GRB

  model, q, zero, features = build_master(
    left_width, right_width, support_size, constant,
    seed=seed, time_limit=timeout, threads=threads,
    symmetry_breaking=True, zero_support_matching=False,
    semantic_component_slack=None,
  )
  # Replace the randomized feasibility objective by the quantity dictated by
  # semantic coverage.  No SolutionLimit: the best bound is scientifically
  # meaningful even if the time limit stops optimization.
  model.Params.SolutionLimit = 2_000_000_000
  excess = []
  for left_word in range(1, 1 << left_width):
    degree = gp.quicksum(
      zero[left_word + (right_word << left_width)]
      for right_word in range(1, 1 << right_width)
    )
    variable = model.addVar(
      lb=0, ub=support_size, vtype=GRB.INTEGER,
      name=f"objective_left_excess_{left_word}",
    )
    model.addConstr(variable >= degree - 1)
    excess.append(variable)
  for right_word in range(1, 1 << right_width):
    degree = gp.quicksum(
      zero[left_word + (right_word << left_width)]
      for left_word in range(1, 1 << left_width)
    )
    variable = model.addVar(
      lb=0, ub=support_size, vtype=GRB.INTEGER,
      name=f"objective_right_excess_{right_word}",
    )
    model.addConstr(variable >= degree - 1)
    excess.append(variable)
  objective = gp.quicksum(excess)
  model.setObjective(objective, GRB.MINIMIZE)
  model.update()

  started = time.monotonic()
  try:
    model.optimize()
    statuses = {
      GRB.OPTIMAL: "optimal",
      GRB.INFEASIBLE: "infeasible",
      GRB.TIME_LIMIT: "timeout",
      GRB.INTERRUPTED: "interrupted",
    }
    payload = {
      "format": "cryptoqubo.maxq2-component-excess.v1",
      "status": statuses.get(model.Status, f"gurobi_{model.Status}"),
      "modulus": modulus,
      "target": 1,
      "left_width": left_width,
      "right_width": right_width,
      "support_size": support_size,
      "required_semantics": len(unit_residues(modulus)),
      "required_component_excess_upper_bound": (
        support_size - len(unit_residues(modulus))
      ),
      "constant": constant,
      "coefficient_bound": 2,
      "auxiliary_variables": 0,
      "elapsed_seconds": time.monotonic() - started,
      "solution_count": int(model.SolCount),
      "node_count": float(model.NodeCount),
      "best_component_excess": (
        int(round(model.ObjVal)) if model.SolCount else None
      ),
      "component_excess_lower_bound": (
        float(model.ObjBound) if model.Status != GRB.INFEASIBLE else None
      ),
      "coefficients": [],
      "zero_rows": [],
      "label_result": None,
    }
    if model.SolCount:
      coefficients = tuple(
        int(round(q[index].X)) for index in range(features.shape[1])
      )
      energies = features @ np.asarray(coefficients, dtype=np.int16)
      rows = tuple(map(int, np.flatnonzero(energies == 0)))
      measured = degree_excess(rows, left_width)
      if measured != int(round(model.ObjVal)):
        raise RuntimeError("component objective disagrees with extracted support")
      payload["coefficients"] = list(coefficients)
      payload["zero_rows"] = list(rows)
      if measured <= payload["required_component_excess_upper_bound"]:
        payload["label_result"] = solve_template(
          modulus, left_width, right_width, coefficients,
          timeout=label_timeout, threads=threads, seed=seed,
          extract_iis=True,
          metadata={"source": "component-excess-optimizer"},
        )
    atomic_json(output, payload)
    return payload
  finally:
    model.dispose()


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--left-width", type=int, required=True)
  parser.add_argument("--right-width", type=int, required=True)
  parser.add_argument("--support-size", type=int, required=True)
  parser.add_argument("--constant", type=int, choices=(1, 2), required=True)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--label-timeout", type=float, default=20.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=20260811)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = run(
    args.modulus, args.left_width, args.right_width, args.support_size,
    args.constant, timeout=args.timeout, label_timeout=args.label_timeout,
    threads=args.threads, seed=args.seed, output=args.output,
  )
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
