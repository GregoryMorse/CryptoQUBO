#!/usr/bin/env python3
"""Search APN-compatible radix coordinates for the exponent-11 state.

For each Frobenius-inequivalent APN monomial ``x -> x**d`` on GF(2**7),
the candidate coordinate library is every nonzero output parity.  A bounded
integer model asks whether at most eight of those Boolean coordinates, plus
an affine function of the seven input bits, span the nonlinear inverse state
modulo 32.  A rank-seven selected parity map preserves the APN/Sidon graph.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = Path(__file__).resolve().parent
for directory in (ROOT, SCRIPTS):
  if str(directory) not in sys.path:
    sys.path.insert(0, str(directory))

from analyze_power_two_mobius_state_width import nonlinear_state


APN_POWER_REPRESENTATIVES = (3, 5, 9, 11, 13, 15, 23, 27, 29, 43, 63)


def multiply(first: int, second: int) -> int:
  """Multiply in GF(2^7) modulo x^7+x+1."""
  result = 0
  while second:
    if second & 1:
      result ^= first
    second >>= 1
    first <<= 1
    if first & 128:
      first ^= 0x83
  return result & 127


def power(value: int, exponent: int) -> int:
  result = 1
  while exponent:
    if exponent & 1:
      result = multiply(result, value)
    value = multiply(value, value)
    exponent >>= 1
  return result


def gf2_rank(values: list[int]) -> int:
  basis: list[int] = []
  for value in values:
    for pivot in basis:
      value = min(value, value ^ pivot)
    if value:
      basis.append(value)
      basis.sort(reverse=True)
  return len(basis)


def differential_uniformity(values: list[int]) -> int:
  maximum = 0
  for difference in range(1, 128):
    counts = [0] * 128
    for value in range(128):
      counts[values[value] ^ values[value ^ difference]] += 1
    maximum = max(maximum, max(counts))
  return maximum


def solve(
    exponent: int,
    time_limit: float,
    threads: int,
    maximum_selected: int,
) -> dict[str, object]:
  import gurobipy as gp
  from gurobipy import GRB

  field_values = [power(value, exponent) for value in range(128)]
  uniformity = differential_uniformity(field_values)
  if uniformity != 2:
    raise AssertionError(f"power {exponent} is not APN: du={uniformity}")
  model = gp.Model(f"apn_state_d{exponent}")
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.TimeLimit = time_limit
  model.Params.MIPGap = 0
  affine = model.addVars(8, vtype=GRB.INTEGER, lb=0, ub=31, name="a")
  weights = model.addVars(255, vtype=GRB.INTEGER, lb=0, ub=31, name="w")
  selected = model.addVars(255, vtype=GRB.BINARY, name="z")
  quotient = model.addVars(128, vtype=GRB.INTEGER, lb=-300, ub=300, name="q")
  for parity in range(255):
    model.addConstr(weights[parity] <= 31 * selected[parity])
  model.addConstr(gp.quicksum(selected.values()) <= maximum_selected)
  for value in range(128):
    image = field_values[value]
    expression = affine[0] + gp.quicksum(
      affine[bit + 1] * ((value >> bit) & 1) for bit in range(7)
    ) + gp.quicksum(
      weights[mask - 1] * ((image & mask).bit_count() & 1)
      for mask in range(1, 256)
    ) - 32 * quotient[value]
    model.addConstr(expression == nonlinear_state(11, value) % 32)
  model.setObjective(gp.quicksum(selected.values()), GRB.MINIMIZE)
  started = time.time()
  model.optimize()
  has_solution = model.SolCount > 0
  masks = [
    mask for mask in range(1, 256)
    if has_solution and selected[mask - 1].X > 0.5
  ]
  return {
    "power_exponent": exponent,
    "differential_uniformity": uniformity,
    "status_code": int(model.Status),
    "status": {
      GRB.OPTIMAL: "sat-optimal",
      GRB.INFEASIBLE: "infeasible",
      GRB.TIME_LIMIT: "time-limit",
    }.get(model.Status, f"gurobi-{model.Status}"),
    "runtime_seconds": time.time() - started,
    "solution_count": int(model.SolCount),
    "objective_bound": (
      float(model.ObjBound) if math.isfinite(model.ObjBound) else None
    ),
    "selected_parity_masks": masks,
    "selected_parity_rank": gf2_rank(masks),
    "affine_coefficients_mod_32": (
      [int(round(affine[index].X)) for index in range(8)]
      if has_solution else []
    ),
    "radix_weights_mod_32": (
      [int(round(weights[mask - 1].X)) for mask in masks]
      if has_solution else []
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--time-limit", type=float, default=60)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--maximum-selected", type=int, default=8)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  records = []
  for exponent in APN_POWER_REPRESENTATIVES:
    record = solve(
      exponent, args.time_limit, args.threads, args.maximum_selected
    )
    records.append(record)
    payload = {
      "format": "cryptoqubo.power-two-apn-state-radix.v1",
      "state_exponent": 11,
      "state_modulus": 32,
      "maximum_selected_coordinates": args.maximum_selected,
      "field_polynomial": "x^7+x+1",
      "records": records,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(record), flush=True)


if __name__ == "__main__":
  main()
