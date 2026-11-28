#!/usr/bin/env python3
"""Find a sparse majority-coordinate radix for inversion modulo ``2**r``.

Raw right-word bits and the affine offset are free basis coordinates.  The
MILP selects the fewest distinct three-input majority truth tables whose
integer weighted sum, together with those raw bits, equals the inverse of
``1+2*y`` modulo ``2**r`` on the complete Boolean cube.

This searches an explicit function dictionary, not arbitrary QUBOs.  A SAT
result is a directly verified radix identity and a candidate circuit grammar;
UNSAT applies only to the selected dictionary depth.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import time


def majority(first: int, second: int, third: int) -> int:
  return int(first + second + third >= 2)


def dictionary(
    exponent: int, depth: int, maximum_input_index: int | None = None,
) -> tuple[list[tuple[int, ...]], list[str]]:
  width = exponent - 1
  active_width = (
    width if maximum_input_index is None
    else min(width, maximum_input_index + 1)
  )
  columns = []
  names = []
  seen = set()
  for first, second, third in itertools.combinations(range(active_width), 3):
    column = tuple(
      majority(
        (word >> first) & 1,
        (word >> second) & 1,
        (word >> third) & 1,
      )
      for word in range(1 << width)
    )
    if column not in seen:
      seen.add(column)
      columns.append(column)
      names.append(f"M(y{first},y{second},y{third})")
  if depth >= 2:
    direct = list(zip(columns, names))
    for inner, inner_name in direct:
      for first, second in itertools.combinations(range(active_width), 2):
        column = tuple(
          majority(
            (word >> first) & 1,
            (word >> second) & 1,
            inner[word],
          )
          for word in range(1 << width)
        )
        if column not in seen:
          seen.add(column)
          columns.append(column)
          names.append(f"M(y{first},y{second},{inner_name})")
  return columns, names


def solve(
    exponent: int, depth: int, timeout: float, threads: int,
    maximum_states: int | None, maximum_input_index: int | None,
):
  import gurobipy as gp

  modulus = 1 << exponent
  width = exponent - 1
  columns, names = dictionary(exponent, depth, maximum_input_index)
  row_count = 1 << width
  targets = [pow(1 + 2 * word, -1, modulus) for word in range(row_count)]

  model = gp.Model(f"dyadic_majority_basis_r{exponent}")
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.TimeLimit = timeout
  model.Params.MIPFocus = 1
  offset = model.addVar(lb=0, ub=modulus - 1, vtype=gp.GRB.INTEGER)
  raw = model.addVars(width, lb=0, ub=modulus - 1, vtype=gp.GRB.INTEGER)
  weights = model.addVars(
    len(columns), lb=0, ub=modulus - 1, vtype=gp.GRB.INTEGER,
  )
  selected = model.addVars(len(columns), vtype=gp.GRB.BINARY)
  quotients = model.addVars(
    row_count, lb=-1, ub=width + len(columns) + 1,
    vtype=gp.GRB.INTEGER,
  )
  for index in range(len(columns)):
    model.addConstr(weights[index] <= (modulus - 1) * selected[index])
  if maximum_states is not None:
    model.addConstr(selected.sum() <= maximum_states)
  for word, target in enumerate(targets):
    model.addConstr(
      offset
      + gp.quicksum(((word >> bit) & 1) * raw[bit]
                    for bit in range(width))
      + gp.quicksum(columns[index][word] * weights[index]
                    for index in range(len(columns))
                    if columns[index][word])
      - modulus * quotients[word] == target
    )
  model.setObjective(selected.sum(), gp.GRB.MINIMIZE)
  started = time.monotonic()
  model.optimize()
  elapsed = time.monotonic() - started
  status = (
    "unsat" if model.Status == gp.GRB.INFEASIBLE
    else "sat" if model.SolCount else "unknown"
  )
  chosen = []
  left_offset = None
  left_basis = []
  if model.SolCount:
    left_offset = int(round(offset.X))
    left_basis = [int(round(raw[index].X)) for index in range(width)]
    for index in range(len(columns)):
      value = int(round(weights[index].X))
      if value:
        chosen.append({"name": names[index], "weight": value})
        left_basis.append(value)
  verified = bool(model.SolCount) and all(
    (
      left_offset
      + sum(int((word >> bit) & 1) * int(round(raw[bit].X))
            for bit in range(width))
      + sum(columns[index][word] * int(round(weights[index].X))
            for index in range(len(columns)))
    ) % modulus == target
    for word, target in enumerate(targets)
  )
  result = {
    "format": "cryptoqubo.dyadic-majority-radix-basis.v1",
    "exponent": exponent, "modulus": modulus,
    "dictionary": (
      "all distinct raw majority triples"
      if depth == 1 else
      "raw majority triples and one nested raw-pair majority layer"
    ),
    "dictionary_depth": depth,
    "maximum_input_index": maximum_input_index,
    "dictionary_size": len(columns), "maximum_states": maximum_states,
    "status": status, "verified": verified, "seconds": elapsed,
    "nodes": float(model.NodeCount),
    "best_bound": float(model.ObjBound) if model.SolCount else None,
    "selected_states": len(chosen), "chosen": chosen,
    "left_offset": left_offset, "left_basis": left_basis,
    "right_offset": 1,
    "right_basis": [1 << (index + 1) for index in range(width)],
    "total_variables": width + len(left_basis) if model.SolCount else None,
  }
  model.dispose()
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("exponent", type=int)
  parser.add_argument("--depth", type=int, choices=(1, 2), default=1)
  parser.add_argument("--maximum-input-index", type=int)
  parser.add_argument("--maximum-states", type=int)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  result = solve(
    args.exponent, args.depth, args.timeout, args.threads,
    args.maximum_states, args.maximum_input_index,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: result[key] for key in (
    "exponent", "dictionary_size", "maximum_states", "status", "verified",
    "selected_states", "total_variables", "seconds", "nodes",
  )}))


if __name__ == "__main__":
  main()
