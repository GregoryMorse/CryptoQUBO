#!/usr/bin/env python3
"""Search a bounded-state QUBO for one 2-adic inverse-lift carry bit.

For an odd residue ``x`` modulo ``2**r``, retain an exact radix sum for
``x**-1 mod 2**r`` as an ordinary integer ``old_sum``.  Its lift modulo
``2**(r+1)`` differs from ``old_sum`` by one top bit.  This script constructs
that carry function from the exact inverse-Mobius chart and asks Gurobi for an
ideal QUBO of its graph with a fixed auxiliary-state budget.

This is deliberately a local search: proving a bounded auxiliary count for
the lift transition is the missing condition behind a linear-size recursive
inverse leaf.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import _majority_optimized_inverse_dag_spec


def carry_table(exponent: int) -> tuple[tuple[int, ...], ...]:
  """Return ``(free bits..., carry)`` rows for the standard source chart."""
  modulus = 1 << exponent
  directions = tuple(1 << bit for bit in range(1, exponent))
  singleton_weights, monomials, majorities = (
    _majority_optimized_inverse_dag_spec(exponent, directions)
  )
  if monomials:
    raise ValueError(
      "the current local probe requires a majority-only source chart"
    )
  output_weights = (
    1,
    *singleton_weights,
    *(weight for _bits, weight in majorities),
  )
  rows = []
  for mask in range(1 << (exponent - 1)):
    free = tuple((mask >> bit) & 1 for bit in range(exponent - 1))
    states = tuple(
      int(sum(free[bit] for bit in bits) >= 2)
      for bits, _weight in majorities
    )
    old_sum = sum(
      weight * value
      for weight, value in zip(output_weights, (1, *free, *states))
    )
    residue = 1 + sum(
      direction * free[bit]
      for bit, direction in enumerate(directions)
    )
    lifted_inverse = pow(residue, -1, 2 * modulus)
    if (lifted_inverse - old_sum) % modulus:
      raise AssertionError("source radix sum is not an inverse lift")
    carry = ((lifted_inverse - old_sum) // modulus) & 1
    rows.append((*free, carry))
  return tuple(rows)


def features(bits: tuple[int, ...]) -> tuple[int, ...]:
  return (
    *bits,
    *(
      bits[first] * bits[second]
      for first in range(len(bits))
      for second in range(first + 1, len(bits))
    ),
    1,
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--source-exponent", type=int, default=8)
  parser.add_argument("--auxiliaries", type=int, default=2)
  parser.add_argument("--coefficient-bound", type=int, default=2)
  parser.add_argument("--timeout", type=float, default=3600)
  parser.add_argument("--threads", type=int, default=16)
  parser.add_argument("--seed", type=int, default=20260806)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if args.auxiliaries < 0 or args.auxiliaries > 5:
    parser.error("require 0 <= auxiliaries <= 5")

  import gurobipy as gp
  from gurobipy import GRB

  graph = set(carry_table(args.source_exponent))
  original_width = args.source_exponent
  auxiliary_words = tuple(
    itertools.product((0, 1), repeat=args.auxiliaries)
  )
  rows = tuple(itertools.product((0, 1), repeat=original_width))
  total_width = original_width + args.auxiliaries
  feature_count = total_width * (total_width + 1) // 2 + 1
  bound = args.coefficient_bound
  maximum_energy = max(1, feature_count * bound * 2)

  with gp.Env(empty=True) as environment:
    environment.setParam("OutputFlag", 1)
    environment.start()
    with gp.Model(env=environment) as model:
      coefficients = model.addVars(
        feature_count,
        lb=[-bound] * (feature_count - 1) + [-8 * bound],
        ub=[bound] * (feature_count - 1) + [8 * bound],
        vtype=GRB.INTEGER,
        name="q",
      )
      selected: dict[tuple[int, int], gp.Var] = {}
      valid_number = 0
      for row in rows:
        valid = row in graph
        if valid:
          selectors = model.addVars(
            len(auxiliary_words), vtype=GRB.BINARY,
            name=f"select_{valid_number}",
          )
          model.addConstr(selectors.sum() == 1)
          valid_number += 1
        for auxiliary_number, auxiliary in enumerate(auxiliary_words):
          vector = features(row + auxiliary)
          energy = gp.quicksum(
            value * coefficients[index]
            for index, value in enumerate(vector) if value
          )
          if valid:
            model.addConstr(energy >= 0)
            model.addConstr(
              energy <= maximum_energy * (1 - selectors[auxiliary_number])
            )
            selected[row, auxiliary_number] = selectors[auxiliary_number]
          else:
            model.addConstr(energy >= 1)

      model.setParam("TimeLimit", args.timeout)
      model.setParam("Threads", args.threads)
      model.setParam("Seed", args.seed)
      model.setParam("MIPFocus", 1)
      model.setParam("IntegralityFocus", 1)
      model.optimize()

      solution = ()
      witnesses = []
      if model.SolCount:
        solution = tuple(
          int(round(coefficients[index].X))
          for index in range(feature_count)
        )
        for row in sorted(graph):
          choices = tuple(
            auxiliary_words[number]
            for number in range(len(auxiliary_words))
            if selected[row, number].X > 0.5
          )
          if len(choices) != 1:
            raise AssertionError("carry graph did not select one witness")
          witnesses.append((row, choices[0]))

      status = {
        GRB.OPTIMAL: "sat",
        GRB.INFEASIBLE: "unsat",
        GRB.TIME_LIMIT: "timeout",
      }.get(model.Status, f"gurobi-{model.Status}")
      payload = {
        "format": "cryptoqubo.power-two-lift-carry-qubo.v1",
        "source_exponent": args.source_exponent,
        "original_variables": original_width,
        "auxiliary_variables": args.auxiliaries,
        "coefficient_bound": bound,
        "status": status,
        "gurobi_status": model.Status,
        "runtime_seconds": model.Runtime,
        "node_count": model.NodeCount,
        "coefficients": list(solution),
        "quality": (
          {
            "max_abs": max(map(abs, solution[:-1]), default=0),
            "nnz": sum(value != 0 for value in solution),
            "l1": sum(map(abs, solution)),
          }
          if solution else None
        ),
        "witnesses": [
          [list(row), list(auxiliary)] for row, auxiliary in witnesses
        ],
      }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    key: payload[key]
    for key in (
      "source_exponent", "auxiliary_variables", "coefficient_bound",
      "status", "runtime_seconds", "node_count", "quality",
    )
  }))


if __name__ == "__main__":
  main()
