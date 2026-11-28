#!/usr/bin/env python3
"""Analyze the affine chart boundary of exact one-state modular leaves.

For base variables ``z`` and one final state bit ``s``, every QUBO is
uniquely ``A(z) + s B(z)``.  The affine form ``B`` is the energy difference
between the two state charts and is structurally meaningful even when a
post-hoc ANF interpolation of the selected labels is not.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.modular_quotient_leaf import _encode_bounded


def _state_split(payload: dict) -> tuple[int, tuple[int, ...]]:
  result = payload["result"]
  coefficients = tuple(map(int, result["coefficients"]))
  variable_count = int(result["input_count"]) + int(
    result["auxiliary_count"]
  )
  state = variable_count - 1
  expected = 1 + variable_count + variable_count * (variable_count - 1) // 2
  if len(coefficients) != expected:
    raise ValueError("coefficient vector has the wrong length")
  linear = coefficients[1:1 + variable_count]
  position = 1 + variable_count
  state_weights = [0] * state
  for first in range(variable_count):
    for second in range(first + 1, variable_count):
      if second == state:
        state_weights[first] = coefficients[position]
      position += 1
  return linear[state], tuple(state_weights)


def _witness_rows(payload: dict):
  modulus = int(payload["modulus"])
  target = int(payload["target"])
  width = len(payload["residue_weights"])
  quotient_weights = tuple(map(int, payload["quotient_weights"]))
  rows = []
  for left, right, state in payload["color_witnesses"]:
    left = int(left)
    right = int(right)
    quotient = (left * right - target) // modulus
    bits = (
      tuple((left >> bit) & 1 for bit in range(width))
      + tuple((right >> bit) & 1 for bit in range(width))
      + _encode_bounded(quotient, quotient_weights)
    )
    rows.append((bits, int(state), left, right, quotient))
  return tuple(rows)


def _minimum_integer_boundary(rows, *, threads: int, time_limit: float):
  import gurobipy as gp
  from gurobipy import GRB

  matrix = np.asarray([(1,) + bits for bits, *_rest in rows], dtype=float)
  signs = np.asarray([1 if state == 0 else -1 for _bits, state, *_ in rows])
  model = gp.Model("minimum_state_boundary")
  model.Params.OutputFlag = 0
  model.Params.Threads = max(1, int(threads))
  model.Params.TimeLimit = max(1.0, float(time_limit))
  weights = model.addMVar(matrix.shape[1], lb=-GRB.INFINITY,
                         vtype=GRB.INTEGER, name="weight")
  maximum = model.addVar(lb=0, vtype=GRB.INTEGER, name="maximum")
  absolute = model.addMVar(matrix.shape[1], lb=0, name="absolute")
  model.addConstr(matrix @ weights * signs >= 1)
  model.addConstr(absolute >= weights)
  model.addConstr(absolute >= -weights)
  model.addConstr(weights <= maximum)
  model.addConstr(weights >= -maximum)
  model.setObjective(maximum, GRB.MINIMIZE)
  model.optimize()
  if not model.SolCount:
    status = int(model.Status)
    model.dispose()
    return None, f"no strict integer boundary; Gurobi status={status}"
  optimum = int(round(maximum.X))
  model.addConstr(maximum <= optimum)
  model.setObjective(absolute.sum(), GRB.MINIMIZE)
  model.optimize()
  recovered = tuple(int(round(value)) for value in weights.X)
  message = (
    f"minimum max coefficient={optimum}; status={int(model.Status)}; "
    f"L1={sum(map(abs, recovered))}"
  )
  model.dispose()
  return recovered, message


def analyze(payload: dict, *, threads: int = 1,
            time_limit: float = 60.0) -> dict:
  if payload.get("format") != "cryptoqubo.modular-quotient-leaf.v1":
    raise ValueError("source is not a canonical modular quotient leaf")
  if int(payload.get("state_bits", 0)) != 1:
    raise ValueError("source must use exactly one state bit")
  rows = _witness_rows(payload)
  bias, weights = _state_split(payload)
  values = tuple(
    bias + sum(coefficient * bit for coefficient, bit in zip(weights, bits))
    for bits, _state, *_rest in rows
  )
  sign_valid = all(
    value >= 0 if state == 0 else value <= 0
    for value, (_bits, state, *_rest) in zip(values, rows)
  )
  if not sign_valid:
    raise AssertionError("stored QUBO state boundary misclassifies a witness")
  strict = all(value != 0 for value in values)
  compact, solver_message = _minimum_integer_boundary(
    rows, threads=threads, time_limit=time_limit
  )
  width = len(payload["residue_weights"])
  names = (
    tuple(f"x{bit}" for bit in range(width))
    + tuple(f"y{bit}" for bit in range(width))
    + tuple(f"q{bit}" for bit in range(len(payload["quotient_weights"])))
  )
  quotient_width = len(payload["quotient_weights"])
  radix_weights = (
    tuple(1 << bit for bit in range(width))
    + tuple(1 << bit for bit in range(width))
    + tuple(map(int, payload["quotient_weights"]))
  )
  families = (
    ("x",) * width + ("y",) * width + ("q",) * quotient_width
  )
  arithmetic = {}
  for family in ("x", "y", "q"):
    ratios = {
      Fraction(coefficient, radix_weight)
      for coefficient, radix_weight, item_family in zip(
        weights, radix_weights, families
      )
      if item_family == family
    }
    if len(ratios) == 1:
      value = ratios.pop()
      arithmetic[family] = (
        value.numerator if value.denominator == 1
        else f"{value.numerator}/{value.denominator}"
      )
    else:
      arithmetic = None
      break
  compact_values = None
  if compact is not None:
    compact_values = tuple(
      compact[0] + sum(
        coefficient * bit
        for coefficient, bit in zip(compact[1:], bits)
      )
      for bits, _state, *_rest in rows
    )
    if not all(
        value > 0 if state == 0 else value < 0
        for value, (_bits, state, *_rest) in zip(compact_values, rows)
    ):
      raise AssertionError("optimized affine boundary is not strict")
  return {
    "format": "cryptoqubo.modular-state-energy-split.v1",
    "modulus": int(payload["modulus"]),
    "target": int(payload["target"]),
    "base_variables": names,
    "identity": "Q(z,s) = A(z) + s*B(z)",
    "state_semantics": "state 0 minimizes when B>=0; state 1 when B<=0",
    "stored_boundary": {
      "bias": bias,
      "weights": weights,
      "strict_on_valid_rows": strict,
      "minimum_absolute_value": min(map(abs, values)),
      "maximum_absolute_coefficient": max(map(abs, (bias,) + weights)),
      "arithmetic_value_parameters": None if arithmetic is None else {
        "bias": bias,
        **arithmetic,
      },
    },
    "minimum_integer_boundary": None if compact is None else {
      "bias": compact[0],
      "weights": compact[1:],
      "maximum_absolute_coefficient": max(map(abs, compact)),
      "l1": sum(map(abs, compact)),
      "minimum_absolute_value": min(map(abs, compact_values)),
    },
    "solver_message": solver_message,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("sources", type=Path, nargs="+")
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--time-limit", type=float, default=60.0)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  results = []
  for source in args.sources:
    payload = json.loads(source.read_text(encoding="utf-8"))
    item = analyze(
      payload, threads=int(args.threads), time_limit=float(args.time_limit)
    )
    item["source"] = source.as_posix()
    results.append(item)
  collection = {
    "format": "cryptoqubo.modular-state-energy-split-catalog.v1",
    "entries": results,
  }
  rendered = json.dumps(collection, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
