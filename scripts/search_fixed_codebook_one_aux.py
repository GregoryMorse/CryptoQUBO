#!/usr/bin/env python3
"""Search one auxiliary color over a fixed modular witness codebook.

For one auxiliary bit ``a``, every QUBO has the form

    Q(x, a) = Q0(x) + a * L(x),

where ``Q0`` is quadratic and ``L`` is affine in the original bits.  Fixing
the original representative in each semantic fiber therefore leaves only one
binary color choice per fiber, rather than one selector per raw witness.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  qubo_energy,
  verify_existential_modular_multiplication_qubo,
)


def parse_basis(text: str) -> tuple[int, ...]:
  result = tuple(int(value) for value in text.split(",") if value)
  if not result:
    raise argparse.ArgumentTypeError("basis cannot be empty")
  return result


def primitive_integer_coefficients(values) -> tuple[int, ...]:
  rational = tuple(
    Fraction(float(value)).limit_denominator(1_000_000)
    for value in values
  )
  denominator = math.lcm(*(value.denominator for value in rational))
  integers = tuple(
    value.numerator * (denominator // value.denominator)
    for value in rational
  )
  divisor = math.gcd(*(abs(value) for value in integers))
  return (
    tuple(value // divisor for value in integers)
    if divisor > 1 else integers
  )


def assemble_one_auxiliary(q0, affine, original_count: int):
  q0 = tuple(q0)
  affine = tuple(affine)
  return (
    *q0[:original_count],
    *q0[original_count:-1],
    *affine[:original_count],
    affine[-1],
    q0[-1],
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--left-basis", type=parse_basis, required=True)
  parser.add_argument("--right-basis", type=parse_basis)
  parser.add_argument("--source-modulus", type=int, default=67)
  parser.add_argument("--source-target", type=int, default=1)
  parser.add_argument("--choice-rank", type=int, default=0)
  parser.add_argument("--timeout", type=float, default=1800.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--initial-rows", type=int, default=8192)
  parser.add_argument("--separation-batch", type=int, default=8192)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  import gurobipy as gp

  right_basis = args.right_basis or args.left_basis
  problem = ExistentialModularMultiplicationProblem(
    args.modulus, args.target, args.left_basis, right_basis
  )
  source = load_modular_cache().get(
    (
      args.source_modulus,
      args.source_target % args.source_modulus,
      False,
    )
  )
  if source is None:
    raise ValueError("source catalog entry is missing")
  if int(source[0]) + int(source[1]) != problem.n or source[7]:
    raise ValueError(
      "source and target need equal original width and zero auxiliaries"
    )
  source_coefficients = tuple(source[6])
  groups = problem.semantic_groups()
  semantics = tuple(sorted(groups))
  codebook = {
    semantic: sorted(groups[semantic], key=lambda row: (
      qubo_energy(source_coefficients, row, ()),
      sum(row),
      row,
    ))[min(args.choice_rank, len(groups[semantic]) - 1)]
    for semantic in semantics
  }

  row_count = 1 << problem.n
  raw = np.arange(row_count, dtype=np.uint64)
  shifts = np.arange(problem.n - 1, -1, -1, dtype=np.uint64)
  bits = ((raw[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  q0_count = problem.n * (problem.n + 1) // 2 + 1
  q0_features = np.empty((row_count, q0_count), dtype=np.int8)
  q0_features[:, :problem.n] = bits
  column = problem.n
  for first in range(problem.n):
    for second in range(first + 1, problem.n):
      q0_features[:, column] = bits[:, first] * bits[:, second]
      column += 1
  q0_features[:, column] = 1
  affine_features = np.column_stack((
    bits, np.ones(row_count, dtype=np.int8)
  ))
  split = len(problem.left_basis)
  left = (
    bits[:, :split]
    @ np.asarray(problem.left_basis, dtype=np.int64)
  ) % problem.modulus
  right = (
    bits[:, split:]
    @ np.asarray(problem.right_basis, dtype=np.int64)
  ) % problem.modulus
  margins = (
    left * right % problem.modulus != problem.target
  ).astype(float)
  selected_rows = np.asarray([
    int("".join(map(str, codebook[semantic])), 2)
    for semantic in semantics
  ], dtype=np.int64)

  model = gp.Model("fixed_codebook_one_auxiliary")
  model.Params.OutputFlag = 0
  model.Params.Seed = args.seed
  model.Params.Threads = args.threads
  model.Params.MIPFocus = 1
  model.Params.IntegralityFocus = 1
  q0 = model.addMVar(q0_count, lb=-gp.GRB.INFINITY, name="q0")
  affine = model.addMVar(
    problem.n + 1, lb=-gp.GRB.INFINITY, name="affine"
  )
  colors = model.addMVar(
    len(semantics), vtype=gp.GRB.BINARY, name="color"
  )
  colors[0].UB = 0.0
  q0.Start = np.asarray(source_coefficients, dtype=float)
  affine.Start = np.zeros(problem.n + 1)
  colors.Start = np.zeros(len(semantics))
  q0_variables = [q0[index].item() for index in range(q0_count)]
  affine_variables = [
    affine[index].item() for index in range(problem.n + 1)
  ]
  for group, row in enumerate(selected_rows):
    model.addGenConstrIndicator(
      colors[group].item(),
      False,
      gp.LinExpr(q0_features[row].tolist(), q0_variables),
      gp.GRB.EQUAL,
      0.0,
      name=f"zero_color_0_{group}",
    )
    model.addGenConstrIndicator(
      colors[group].item(),
      True,
      gp.LinExpr(q0_features[row].tolist(), q0_variables)
      + gp.LinExpr(
        affine_features[row].tolist(), affine_variables
      ),
      gp.GRB.EQUAL,
      0.0,
      name=f"zero_color_1_{group}",
    )
  model.setObjective(0.0)

  active: set[int] = set()

  def add_rows(rows):
    new_rows = tuple(int(row) for row in rows if int(row) not in active)
    if not new_rows:
      return
    chosen = np.asarray(new_rows, dtype=np.int64)
    model.addMConstr(
      q0_features[chosen].astype(float),
      q0,
      gp.GRB.GREATER_EQUAL,
      margins[chosen],
      name="layer_zero",
    )
    model.addConstr(
      q0_features[chosen].astype(float) @ q0
      + affine_features[chosen].astype(float) @ affine
      >= margins[chosen],
      name="layer_one",
    )
    active.update(new_rows)

  stride = max(1, row_count // max(1, args.initial_rows))
  add_rows(range(0, row_count, stride))
  add_rows(selected_rows)
  deadline = time.monotonic() + args.timeout
  status = "timeout"
  q0_values = affine_values = color_values = None
  while True:
    remaining = deadline - time.monotonic()
    if remaining <= 0:
      break
    model.Params.TimeLimit = remaining
    model.optimize()
    if model.SolCount == 0:
      status = (
        "unsat" if model.Status == gp.GRB.INFEASIBLE else "timeout"
      )
      break
    q0_values = q0.X.copy()
    affine_values = affine.X.copy()
    color_values = np.rint(colors.X).astype(int)
    energy_zero = q0_features @ q0_values
    energy_one = energy_zero + affine_features @ affine_values
    gaps = np.maximum(margins - energy_zero, margins - energy_one)
    violated = np.flatnonzero(gaps > 1e-7)
    new_rows = [
      int(row) for row in violated if int(row) not in active
    ]
    if not new_rows:
      status = "sat"
      break
    new_rows.sort(key=lambda row: gaps[row], reverse=True)
    add_rows(new_rows[:args.separation_batch])

  if status == "sat":
    # Freeze the discrete discovery and recover a small basic LP solution.
    # A zero-objective unbounded feasibility model often returns a noisy
    # interior point that is logically valid but reconstructs poorly.
    for group, color in enumerate(color_values):
      colors[group].LB = float(color)
      colors[group].UB = float(color)
    absolute_q0 = model.addMVar(q0_count, lb=0.0, name="absolute_q0")
    absolute_affine = model.addMVar(
      problem.n + 1, lb=0.0, name="absolute_affine"
    )
    model.addConstr(absolute_q0 >= q0)
    model.addConstr(absolute_q0 >= -q0)
    model.addConstr(absolute_affine >= affine)
    model.addConstr(absolute_affine >= -affine)
    model.setObjective(
      absolute_q0.sum() + absolute_affine.sum(), gp.GRB.MINIMIZE
    )
    while True:
      remaining = deadline - time.monotonic()
      if remaining <= 0:
        status = "timeout"
        break
      model.Params.TimeLimit = remaining
      model.optimize()
      if model.SolCount == 0:
        status = "timeout"
        break
      q0_values = q0.X.copy()
      affine_values = affine.X.copy()
      energy_zero = q0_features @ q0_values
      energy_one = energy_zero + affine_features @ affine_values
      gaps = np.maximum(margins - energy_zero, margins - energy_one)
      violated = np.flatnonzero(gaps > 1e-7)
      new_rows = [
        int(row) for row in violated if int(row) not in active
      ]
      if not new_rows:
        break
      new_rows.sort(key=lambda row: gaps[row], reverse=True)
      add_rows(new_rows[:args.separation_batch])

  coefficients = ()
  witnesses = ()
  message = status
  if status == "sat":
    candidate = primitive_integer_coefficients(
      assemble_one_auxiliary(q0_values, affine_values, problem.n)
    )
    verified, message, witnesses = (
      verify_existential_modular_multiplication_qubo(
        problem, candidate, 1
      )
    )
    if verified:
      coefficients = candidate
    else:
      status = "rational_reconstruction_failure"
  model.dispose()
  payload = {
    "search": "fixed-codebook-one-auxiliary-color",
    "source_modulus": args.source_modulus,
    "source_target": args.source_target,
    "choice_rank": args.choice_rank,
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "original_bits": problem.n,
    "auxiliary_bits": 1,
    "status": status,
    "message": message,
    "seed": args.seed,
    "selected_auxiliary_colors": (
      list(map(int, color_values)) if color_values is not None else []
    ),
    "coefficients": list(coefficients),
    "zero_witnesses": list(witnesses),
  }
  serialized = json.dumps(payload, indent=2) + "\n"
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(serialized, encoding="utf-8")
    print(json.dumps({
      "status": status,
      "coefficient_count": len(coefficients),
      "active_rows": len(active),
      "output": str(args.output),
    }))
  else:
    print(serialized, end="")


if __name__ == "__main__":
  main()
