#!/usr/bin/env python3
"""Prove fixed-relation max-Q and sparsity bounds for catalog gadgets.

The scope is deliberately precise: variable names and the complete physical
zero relation are fixed.  The MILP searches every integer quadratic function
on those variables.  It therefore proves the minimum coefficient bound for
that physical relation, but it does not prove that fewer witness variables
cannot encode the projected interface relation.
"""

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

from sat_qubo.gadget_catalog import build_gadget_catalog


def feature_row(bits: tuple[int, ...]) -> tuple[int, ...]:
  return (
    1,
    *bits,
    *(bits[first] * bits[second]
      for first in range(len(bits))
      for second in range(first + 1, len(bits))),
  )


def solve_bound(gadget, bound: int, timeout: float, threads: int) -> dict:
  import gurobipy as gp

  rows = tuple(itertools.product((0, 1), repeat=len(gadget.variables)))
  features = tuple(feature_row(row) for row in rows)
  valid = tuple(bool(gadget.predicate(row)) for row in rows)
  dimension = len(features[0])
  model = gp.Model(f"gadget_{gadget.identifier}_q{bound}")
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.TimeLimit = timeout
  coefficient = model.addVars(
    dimension, lb=-bound, ub=bound, vtype=gp.GRB.INTEGER, name="q",
  )
  used = model.addVars(dimension, vtype=gp.GRB.BINARY, name="used")
  for index in range(dimension):
    model.addConstr(coefficient[index] <= bound * used[index])
    model.addConstr(coefficient[index] >= -bound * used[index])
  for row, is_valid in zip(features, valid):
    energy = gp.quicksum(
      value * coefficient[index]
      for index, value in enumerate(row) if value
    )
    if is_valid:
      model.addConstr(energy == 0)
    else:
      model.addConstr(energy >= 1)
  model.setObjective(used.sum(), gp.GRB.MINIMIZE)
  started = time.monotonic()
  model.optimize()
  elapsed = time.monotonic() - started
  if model.Status == gp.GRB.INFEASIBLE:
    status = "unsat"
  elif model.SolCount:
    status = "sat"
  else:
    status = "unknown"
  vector = (
    [int(round(coefficient[index].X)) for index in range(dimension)]
    if model.SolCount else []
  )
  verified = bool(vector) and all(
    (sum(value * q for value, q in zip(row, vector)) == 0) == is_valid
    and sum(value * q for value, q in zip(row, vector)) >= 0
    for row, is_valid in zip(features, valid)
  )
  result = {
    "bound": bound,
    "status": status,
    "verified": verified,
    "seconds": elapsed,
    "nodes": float(model.NodeCount),
    "nonzero_coefficients": (
      sum(value != 0 for value in vector) if vector else None
    ),
    "coefficient_vector": vector,
  }
  model.dispose()
  return result


def audit_gadget(gadget, timeout: float, threads: int) -> dict:
  incumbent_bound = gadget.audit()["max_abs_coefficient"]
  attempts = []
  minimum = None
  for bound in range(1, incumbent_bound + 1):
    attempt = solve_bound(gadget, bound, timeout, threads)
    attempts.append(attempt)
    if attempt["status"] == "sat":
      minimum = bound
      break
    if attempt["status"] == "unknown":
      break
  exact = (
    minimum is not None
    and all(item["status"] == "unsat" for item in attempts[:-1])
  )
  return {
    "id": gadget.identifier,
    "physical_variables": len(gadget.variables),
    "incumbent_maxQ": incumbent_bound,
    "minimum_fixed_relation_maxQ": minimum,
    "minimum_fixed_relation_maxQ_proven": exact,
    "scope": (
      "complete integer quadratic functions on the same physical variables "
      "and exact same zero relation; witness-count minimality not claimed"
    ),
    "attempts": attempts,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--maximum-variables", type=int, default=6)
  parser.add_argument("--timeout", type=float, default=60.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  records = []
  for gadget in build_gadget_catalog():
    if len(gadget.variables) > args.maximum_variables:
      continue
    record = audit_gadget(gadget, args.timeout, args.threads)
    records.append(record)
    print(json.dumps({key: record[key] for key in (
      "id", "incumbent_maxQ", "minimum_fixed_relation_maxQ",
      "minimum_fixed_relation_maxQ_proven",
    )}), flush=True)
  payload = {
    "format": "cryptoqubo.qubo-gadget-minimality.v1",
    "records": records,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)


if __name__ == "__main__":
  main()
