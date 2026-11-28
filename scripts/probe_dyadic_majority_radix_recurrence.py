#!/usr/bin/env python3
"""Test the observed two-majority-per-width dyadic inverse grammar.

The right word is the ordinary odd integer ``1 + 2*y``.  The candidate left
chart exposes every right bit plus the recursively nested majority family

  M(0,1,2), M(0,1,3),
  M(0,1,j), M(0,2,j-1) for 4 <= j <= r-5.

Only the affine output weights are solved.  Consequently SAT proves that the
fixed Boolean grammar represents inversion modulo ``2**r``; UNSAT disproves
this grammar at that width.  This is an arithmetic/radix test, not yet a QUBO
separator test.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import time


def majority(first: int, second: int, third: int) -> int:
  return int(first + second + third >= 2)


def majority_triples(exponent: int) -> tuple[tuple[int, int, int], ...]:
  if exponent < 8:
    raise ValueError("the observed grammar starts at exponent 8")
  triples = [(0, 1, 2), (0, 1, 3)]
  for newest in range(4, exponent - 4):
    triples.extend(((0, 1, newest), (0, 2, newest - 1)))
  return tuple(triples)


def solve(exponent: int, timeout: float, threads: int) -> dict:
  import gurobipy as gp

  modulus = 1 << exponent
  right_width = exponent - 1
  triples = majority_triples(exponent)
  feature_rows = []
  targets = []
  for word in range(1 << right_width):
    bits = tuple((word >> index) & 1 for index in range(right_width))
    feature_rows.append((
      1, *bits,
      *(majority(bits[a], bits[b], bits[c]) for a, b, c in triples),
    ))
    targets.append(pow(1 + 2 * word, -1, modulus))

  model = gp.Model(f"dyadic_majority_radix_r{exponent}")
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.TimeLimit = timeout
  weights = model.addVars(
    len(feature_rows[0]), lb=0, ub=modulus - 1,
    vtype=gp.GRB.INTEGER, name="weight",
  )
  quotients = model.addVars(
    len(feature_rows), lb=-1, ub=len(feature_rows[0]),
    vtype=gp.GRB.INTEGER, name="quotient",
  )
  for row_index, (row, target) in enumerate(zip(feature_rows, targets)):
    model.addConstr(
      gp.quicksum(value * weights[index]
                  for index, value in enumerate(row) if value)
      - modulus * quotients[row_index] == target
    )
  model.setObjective(0.0)
  started = time.monotonic()
  model.optimize()
  elapsed = time.monotonic() - started
  if model.Status == gp.GRB.INFEASIBLE:
    status = "unsat"
  elif model.SolCount:
    status = "sat"
  else:
    status = "unknown"
  recovered = (
    tuple(int(round(weights[index].X))
          for index in range(len(feature_rows[0])))
    if model.SolCount else ()
  )
  verified = bool(recovered) and all(
    sum(coefficient * value for coefficient, value in zip(recovered, row))
    % modulus == target
    for row, target in zip(feature_rows, targets)
  )
  result = {
    "exponent": exponent,
    "modulus": modulus,
    "right_width": right_width,
    "majority_triples": [list(triple) for triple in triples],
    "majority_states": len(triples),
    "left_width": right_width + len(triples),
    "total_variables": 2 * right_width + len(triples),
    "status": status,
    "verified": verified,
    "seconds": elapsed,
    "nodes": float(model.NodeCount),
    "left_offset": recovered[0] if recovered else None,
    "left_basis": list(recovered[1:]) if recovered else [],
    "right_offset": 1,
    "right_basis": [1 << (index + 1) for index in range(right_width)],
  }
  model.dispose()
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--minimum-exponent", type=int, default=8)
  parser.add_argument("--maximum-exponent", type=int, default=12)
  parser.add_argument("--timeout", type=float, default=60.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  results = []
  for exponent in range(args.minimum_exponent, args.maximum_exponent + 1):
    result = solve(exponent, args.timeout, args.threads)
    results.append(result)
    print(json.dumps({key: result[key] for key in (
      "exponent", "total_variables", "majority_states", "status",
      "verified", "seconds", "nodes",
    )}), flush=True)
  payload = {
    "format": "cryptoqubo.dyadic-majority-radix-recurrence.v1",
    "results": results,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)


if __name__ == "__main__":
  main()
