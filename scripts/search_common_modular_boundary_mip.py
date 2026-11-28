#!/usr/bin/env python3
"""Search for one arithmetic exposure-boundary direction shared by primes."""

from __future__ import annotations

import argparse
from fractions import Fraction
from functools import reduce
import itertools
import json
from math import gcd, lcm
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import _lifted_bits
from scripts.extract_modular_quotient_farkas import (
  _bounded_weights,
  _encode,
  _feature_matrix,
)


def _pair_index(variable_count: int, first: int, second: int) -> int:
  position = 1 + variable_count
  for left in range(variable_count):
    for right in range(left + 1, variable_count):
      if (left, right) == (first, second):
        return position
      position += 1
  raise ValueError("invalid coefficient pair")


def _primitive(values, max_denominator: int = 1_000_000):
  fractions = tuple(
    Fraction(float(value)).limit_denominator(max_denominator)
    for value in values
  )
  denominator = reduce(lcm, (value.denominator for value in fractions), 1)
  integers = tuple(
    value.numerator * (denominator // value.denominator)
    for value in fractions
  )
  divisor = reduce(gcd, map(abs, integers), 0)
  if not divisor:
    return integers
  integers = tuple(value // divisor for value in integers)
  first = next((value for value in integers if value), 1)
  return tuple(-value for value in integers) if first < 0 else integers


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("moduli", type=int, nargs="+")
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--time-limit", type=float, default=3600.0)
  parser.add_argument(
    "--minimum-margin", type=float, default=1e-5,
    help="normalized positive margin required before accepting a candidate",
  )
  parser.add_argument(
    "--base-chart-template",
    choices=("unrestricted", "column-channels"),
    default="unrestricted",
  )
  parser.add_argument("--chart-channels", type=int, default=2)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  import gurobipy as gp
  from gurobipy import GRB
  from scipy import sparse

  moduli = tuple(dict.fromkeys(map(int, args.moduli)))
  if any(modulus < 3 for modulus in moduli):
    raise ValueError("moduli must be at least three")
  channels = int(args.chart_channels)
  if channels < 1:
    raise ValueError("chart channel count must be positive")

  model = gp.Model("common-modular-arithmetic-boundary")
  model.Params.OutputFlag = 1
  model.Params.Threads = int(args.threads)
  model.Params.TimeLimit = float(args.time_limit)
  model.Params.NumericFocus = 3
  model.Params.FeasibilityTol = 1e-9
  model.Params.OptimalityTol = 1e-9
  model.Params.MIPFocus = 1
  model.Params.DualReductions = 0

  boundary = model.addMVar(4, lb=-GRB.INFINITY, name="boundary")
  boundary_abs = model.addMVar(4, lb=0.0, name="boundary_abs")
  model.addConstr(boundary_abs >= boundary)
  model.addConstr(boundary_abs >= -boundary)
  model.addConstr(boundary_abs.sum() <= 1.0, name="boundary_normalization")
  gamma = model.addVar(lb=0.0, ub=1.0, name="common_margin")
  minimum_margin = float(args.minimum_margin)
  if not 0 < minimum_margin <= 1:
    raise ValueError("minimum margin must be in (0,1]")
  model.addConstr(gamma >= minimum_margin, name="positive_common_margin")
  instances = []

  for modulus in moduli:
    target = int(args.target) % modulus
    width = (modulus - 1).bit_length()
    quotient_weights = _bounded_weights(modulus - 2)
    quotient_width = len(quotient_weights)
    input_count = 2 * width
    auxiliary_count = quotient_width + 1
    variable_count = input_count + auxiliary_count
    semantic_rows = tuple(itertools.product((0, 1), repeat=input_count))

    def values(row):
      return (
        sum(bit << index for index, bit in enumerate(row[:width])),
        sum(bit << index for index, bit in enumerate(row[width:])),
      )

    predicate = np.asarray(tuple(
      left < modulus and right < modulus and left * right % modulus == target
      for row in semantic_rows for left, right in (values(row),)
    ), dtype=bool)
    care = np.asarray(tuple(
      left < modulus and right < modulus
      for row in semantic_rows for left, right in (values(row),)
    ), dtype=bool)
    true_rows = tuple(map(int, np.flatnonzero(predicate)))
    quotient_by_semantic = []
    for row in semantic_rows:
      left, right = values(row)
      quotient = min(max(0, (left * right - target) // modulus), modulus - 2)
      quotient_by_semantic.append(_encode(quotient, quotient_weights))

    bits = _lifted_bits(variable_count)
    features = _feature_matrix(bits).astype(np.float64)
    coefficient_count = features.shape[1]
    coefficients = model.addMVar(
      coefficient_count, lb=-GRB.INFINITY, name=f"q_{modulus}"
    )
    state_variable = variable_count - 1
    model.addConstr(coefficients[1 + state_variable] == boundary[0])
    base_weights = (
      tuple(1 << bit for bit in range(width))
      + tuple(1 << bit for bit in range(width))
      + quotient_weights
    )
    families = (1,) * width + (2,) * width + (3,) * quotient_width
    for variable, (weight, family) in enumerate(zip(base_weights, families)):
      model.addConstr(
        coefficients[_pair_index(variable_count, variable, state_variable)]
        == weight * boundary[family]
      )

    if args.base_chart_template == "column-channels":
      sizes = (width, width, quotient_width)
      starts = (0, width, 2 * width)
      parameters = {}
      for first_group in range(3):
        for second_group in range(first_group, 3):
          for first_offset in range(sizes[first_group]):
            for second_offset in range(sizes[second_group]):
              first = starts[first_group] + first_offset
              second = starts[second_group] + second_offset
              if first >= second:
                continue
              column = first_offset + second_offset
              displacement = second_offset - first_offset
              key = first_group, second_group, column
              if key not in parameters:
                parameters[key] = model.addMVar(
                  channels, lb=-GRB.INFINITY,
                  name=(
                    f"channel_{modulus}_{first_group}_{second_group}_{column}"
                  ),
                )
              model.addConstr(
                coefficients[_pair_index(variable_count, first, second)]
                == gp.quicksum(
                  parameters[key][degree] * displacement ** degree
                  for degree in range(channels)
                )
              )

    lower = np.repeat(care & ~predicate, 1 << auxiliary_count).astype(float)
    augmented = sparse.hstack((
      sparse.csr_matrix(features),
      sparse.csr_matrix(-lower.reshape(-1, 1)),
    ), format="csr")
    model.addMConstr(
      augmented,
      gp.MVar.fromlist([*coefficients.tolist(), gamma]),
      GRB.GREATER_EQUAL,
      np.zeros(features.shape[0]),
      name=f"lower_{modulus}",
    )

    states = model.addMVar(
      len(true_rows), vtype=GRB.BINARY, name=f"state_{modulus}"
    )
    for position, semantic in enumerate(true_rows):
      left, right = values(semantic_rows[semantic])
      quotient = (left * right - target) // modulus
      difference = (
        boundary[0] + left * boundary[1] + right * boundary[2]
        + quotient * boundary[3]
      )
      model.addGenConstrIndicator(
        states[position], False, difference >= 0,
        name=f"boundary_sign_{modulus}_{position}_0",
      )
      model.addGenConstrIndicator(
        states[position], True, difference <= 0,
        name=f"boundary_sign_{modulus}_{position}_1",
      )
      quotient_index = 0
      for bit in quotient_by_semantic[semantic]:
        quotient_index = (quotient_index << 1) | bit
      base = (semantic << auxiliary_count) | (quotient_index << 1)
      energy_zero = features[base] @ coefficients
      energy_one = features[base | 1] @ coefficients
      model.addGenConstrIndicator(
        states[position], False, energy_zero == 0,
        name=f"select_{modulus}_{position}_0",
      )
      model.addGenConstrIndicator(
        states[position], True, energy_one == 0,
        name=f"select_{modulus}_{position}_1",
      )
    model.addConstr(states[0] == 0, name=f"complement_{modulus}")
    instances.append({
      "modulus": modulus,
      "width": width,
      "quotient_weights": quotient_weights,
      "true_rows": true_rows,
      "semantic_rows": semantic_rows,
      "states": states,
    })

  # This is a candidate generator, not a margin optimizer.  Stop at the first
  # normalized positive common slice, then use the independent deterministic
  # ray solver for exact prime-by-prime acceptance.
  model.setObjective(0.0)
  started = perf_counter()
  model.optimize()
  runtime = perf_counter() - started
  achieved = float(gamma.X) if model.SolCount else None
  candidate = None
  if (
    model.SolCount and achieved is not None
    and achieved >= minimum_margin * 0.99
  ):
    candidate = _primitive(boundary.X)
  payload = {
    "format": "cryptoqubo.common-modular-boundary-mip.v1",
    "moduli": moduli,
    "target": int(args.target),
    "base_chart_template": str(args.base_chart_template),
    "chart_channels": channels,
    "status": (
      "candidate" if candidate is not None
      else "infeasible" if model.Status == GRB.INFEASIBLE else "unknown"
    ),
    "mip_status": int(model.Status),
    "runtime": runtime,
    "node_count": float(model.NodeCount),
    "solution_count": int(model.SolCount),
    "achieved_margin": achieved,
    "minimum_margin": minimum_margin,
    "boundary_floating": (
      None if not model.SolCount else tuple(map(float, boundary.X))
    ),
    "boundary_candidate": candidate,
    "state_witnesses": {
      str(instance["modulus"]): tuple(
        (*(
          sum(bit << index for index, bit in enumerate(
            instance["semantic_rows"][row][:instance["width"]]
          )),
          sum(bit << index for index, bit in enumerate(
            instance["semantic_rows"][row][instance["width"]:]
          )),
        ), int(value > 0.5))
        for row, value in zip(instance["true_rows"], instance["states"].X)
      ) if model.SolCount else ()
      for instance in instances
    },
    "acceptance": (
      "candidate only; rerun every modulus with the deterministic exact "
      "--state-boundary-template ray solver before counting"
    ),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    "status": payload["status"],
    "margin": achieved,
    "candidate": candidate,
    "runtime": runtime,
    "nodes": float(model.NodeCount),
  }))
  model.dispose()


if __name__ == "__main__":
  main()
