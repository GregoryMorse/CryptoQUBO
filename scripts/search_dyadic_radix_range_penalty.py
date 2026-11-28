#!/usr/bin/env python3
"""Synthesize a one-sided exact range penalty for a dyadic Mobius radix.

For a subset-sum radix ``basis`` modulo ``2**r``, find a quadratic Boolean
function that is globally nonnegative, vanishes exactly when the decoded
residue lies in an allowed interval, and is at least one otherwise.  The
search never labels multiplication/factor witnesses: its four exact oracles
cover the in-band minimum and maximum and the two out-of-band intervals.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import random
import sys
import time
from typing import Sequence

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import numpy as np

from sat_qubo.modular_qubo import (
  direct_power_of_two_unit_product_qubo_q2_sparse,
)
from scripts.search_dyadic_mobius_range_filter import quadratic_features


def residue(bits: Sequence[int], basis: Sequence[int], modulus: int) -> int:
  return sum(bit * weight for bit, weight in zip(bits, basis)) % modulus


def _extreme_words(
    coefficients: Sequence[int],
    basis: Sequence[int],
    modulus: int,
    residue_minimum: int,
    residue_maximum: int,
    *,
    sense: str,
    violating_threshold: float,
    threads: int,
    time_limit: float,
    seed: int,
    batch_size: int,
) -> tuple[str, float | None, tuple[tuple[int, ...], ...]]:
  import gurobipy as gp

  variables = len(basis)
  model = gp.Model("dyadic_radix_range_oracle")
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.Seed = seed
  model.Params.MIPFocus = 1
  bits = model.addMVar(variables, vtype=gp.GRB.BINARY, name="bit")
  products = []
  for first in range(variables):
    for second in range(first + 1, variables):
      product = model.addVar(vtype=gp.GRB.BINARY, name=f"p_{first}_{second}")
      model.addConstr(product <= bits[first])
      model.addConstr(product <= bits[second])
      model.addConstr(product >= bits[first] + bits[second] - 1)
      products.append(product)
  raw = gp.quicksum(
    int(weight) * bits[index] for index, weight in enumerate(basis)
  )
  quotient = model.addVar(
    lb=0,
    ub=sum(map(int, basis)) // modulus,
    vtype=gp.GRB.INTEGER,
    name="quotient",
  )
  decoded = raw - modulus * quotient
  model.addConstr(decoded >= residue_minimum)
  model.addConstr(decoded <= residue_maximum)

  objective = gp.LinExpr(float(coefficients[0]))
  position = 1
  for index in range(variables):
    objective += float(coefficients[position]) * bits[index]
    position += 1
  for product in products:
    objective += float(coefficients[position]) * product
    position += 1
  direction = gp.GRB.MINIMIZE if sense == "min" else gp.GRB.MAXIMIZE
  model.setObjective(objective, direction)

  started = time.perf_counter()
  value = None
  violations = []
  status = "optimal"
  for number in range(batch_size):
    remaining = time_limit - (time.perf_counter() - started)
    if remaining <= 0:
      status = "timeout"
      break
    model.Params.TimeLimit = remaining
    model.optimize()
    if model.Status != gp.GRB.OPTIMAL:
      status = {
        gp.GRB.TIME_LIMIT: "timeout",
        gp.GRB.INFEASIBLE: "empty_region",
      }.get(model.Status, f"gurobi_{model.Status}")
      break
    current = float(model.ObjVal)
    if value is None:
      value = current
    violates = (
      current < violating_threshold - 1e-7
      if sense == "min"
      else current > violating_threshold + 1e-7
    )
    if not violates:
      break
    word = tuple(int(round(item)) for item in bits.X.tolist())
    violations.append(word)
    model.addConstr(gp.quicksum(
      (1 - bits[index]) if bit else bits[index]
      for index, bit in enumerate(word)
    ) >= 1, name=f"exclude_{number}")
  model.dispose()
  return status, value, tuple(dict.fromkeys(violations))


def search(
    exponent: int,
    target: int,
    factor_bits: int,
    side: str,
    coefficient_bound: int,
    *,
    threads: int,
    time_limit: float,
    oracle_time_limit: float,
    maximum_iterations: int,
    batch_size: int,
    seed: int,
) -> dict:
  import gurobipy as gp

  problem, _encoding = direct_power_of_two_unit_product_qubo_q2_sparse(
    exponent, target
  )
  basis = tuple(
    problem.left_basis if side == "left" else problem.right_basis
  )
  modulus = 1 << exponent
  minimum = (1 << (factor_bits - 1)) + 1
  maximum = (1 << factor_bits) - 1
  variables = len(basis)
  feature_count = 1 + variables + variables * (variables - 1) // 2

  model = gp.Model(f"dyadic_{side}_range_master")
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.Seed = seed
  model.Params.MIPFocus = 1
  model.Params.IntegralityFocus = 1
  coefficients = model.addMVar(
    feature_count,
    lb=-coefficient_bound,
    ub=coefficient_bound,
    vtype=gp.GRB.INTEGER,
    name="coefficient",
  )
  magnitudes = model.addMVar(
    feature_count,
    lb=0,
    ub=coefficient_bound,
    vtype=gp.GRB.CONTINUOUS,
    name="absolute_coefficient",
  )
  model.addConstr(magnitudes >= coefficients)
  model.addConstr(magnitudes >= -coefficients)
  model.setObjective(magnitudes.sum(), gp.GRB.MINIMIZE)

  rng = random.Random(seed)
  seed_words = {
    (0,) * variables,
    (1,) * variables,
    *(tuple(int(index == selected) for index in range(variables))
      for selected in range(variables)),
    *(tuple(int(index != selected) for index in range(variables))
      for selected in range(variables)),
    *(tuple(rng.getrandbits(1) for _ in range(variables))
      for _ in range(256)),
  }
  constrained: dict[tuple[int, ...], str] = {}

  def add_word(word: tuple[int, ...]) -> None:
    if word in constrained:
      return
    decoded = residue(word, basis, modulus)
    feature = quadratic_features(word)
    if minimum <= decoded <= maximum:
      model.addConstr(feature @ coefficients == 0)
      constrained[word] = "zero"
    else:
      model.addConstr(feature @ coefficients >= 1)
      constrained[word] = "positive"

  for word in seed_words:
    add_word(word)

  started = time.perf_counter()
  incumbent: tuple[int, ...] = ()
  status = "iteration_limit"
  extrema = {}
  for iteration in range(maximum_iterations):
    remaining = time_limit - (time.perf_counter() - started)
    if remaining <= 0:
      status = "master_timeout"
      break
    model.Params.TimeLimit = remaining
    model.optimize()
    if not model.SolCount:
      status = (
        "unsat_within_bound"
        if model.Status == gp.GRB.INFEASIBLE else "master_timeout"
      )
      break
    incumbent = tuple(int(round(value)) for value in coefficients.X.tolist())
    checks = (
      ("band_min", minimum, maximum, "min", 0.0),
      ("band_max", minimum, maximum, "max", 0.0),
      ("low_min", 0, minimum - 1, "min", 1.0),
      ("high_min", maximum + 1, modulus - 1, "min", 1.0),
    )
    new_words = []
    for number, (name, low, high, sense, threshold) in enumerate(checks):
      oracle_status, value, words = _extreme_words(
        incumbent,
        basis,
        modulus,
        low,
        high,
        sense=sense,
        violating_threshold=threshold,
        threads=threads,
        time_limit=oracle_time_limit,
        seed=seed + 1000 * iteration + number,
        batch_size=batch_size,
      )
      extrema[name] = {"status": oracle_status, "value": value}
      if oracle_status not in ("optimal", "empty_region"):
        status = "oracle_timeout"
        break
      new_words.extend(word for word in words if word not in constrained)
    else:
      if not new_words:
        status = "sat"
        break
      for word in dict.fromkeys(new_words):
        add_word(word)
      continue
    break

  runtime = time.perf_counter() - started
  model.dispose()
  return {
    "schema": "cryptoqubo.dyadic-radix-range-penalty.v1",
    "exponent": exponent,
    "target": target,
    "factor_bits": factor_bits,
    "side": side,
    "basis": list(basis),
    "modulus": modulus,
    "minimum": minimum,
    "maximum": maximum,
    "variables": variables,
    "coefficient_bound": coefficient_bound,
    "status": status,
    "iterations": iteration + 1,
    "constrained_words": len(constrained),
    "runtime_seconds": runtime,
    "extrema": extrema,
    "coefficients": list(incumbent),
    "maximum_absolute_coefficient": (
      max(map(abs, incumbent), default=0) if incumbent else None
    ),
    "nonzero_coefficients": (
      sum(value != 0 for value in incumbent) if incumbent else None
    ),
    "proof": (
      "four exact modular-residue extrema cover the complete Boolean cube"
      if status == "sat" else "incomplete"
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--exponent", type=int, required=True)
  parser.add_argument("--target", type=int, required=True)
  parser.add_argument("--factor-bits", type=int, required=True)
  parser.add_argument("--side", choices=("left", "right"), required=True)
  parser.add_argument("--coefficient-bound", type=int, required=True)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--time-limit", type=float, default=900)
  parser.add_argument("--oracle-time-limit", type=float, default=180)
  parser.add_argument("--maximum-iterations", type=int, default=64)
  parser.add_argument("--batch-size", type=int, default=64)
  parser.add_argument("--seed", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  result = search(
    args.exponent,
    args.target,
    args.factor_bits,
    args.side,
    args.coefficient_bound,
    threads=args.threads,
    time_limit=args.time_limit,
    oracle_time_limit=args.oracle_time_limit,
    maximum_iterations=args.maximum_iterations,
    batch_size=args.batch_size,
    seed=args.seed,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({key: result[key] for key in (
    "exponent", "target", "factor_bits", "side", "variables",
    "coefficient_bound", "status", "iterations", "constrained_words",
    "runtime_seconds", "maximum_absolute_coefficient",
    "nonzero_coefficients", "extrema",
  )}))


if __name__ == "__main__":
  main()
