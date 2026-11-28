#!/usr/bin/env python3
"""Search four coupled QUBO layers for a fixed codebook and two auxiliaries."""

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


def primitive(values) -> tuple[int, ...]:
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


def assemble(q0, affine_a, affine_b, cross, n):
  q0 = tuple(q0)
  affine_a = tuple(affine_a)
  affine_b = tuple(affine_b)
  return (
    *q0[:n],
    *q0[n:-1],
    *affine_a[:n],
    *affine_b[:n],
    affine_a[-1],
    affine_b[-1],
    cross,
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
  parser.add_argument("--timeout", type=float, default=3600.0)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--initial-rows", type=int, default=8192)
  parser.add_argument("--separation-batch", type=int, default=8192)
  parser.add_argument("--recovery-timeout", type=float, default=600.0)
  parser.add_argument("--integer-bound", type=int, default=1_000_000)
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
  if source is None or source[7]:
    raise ValueError("a zero-auxiliary source catalog entry is required")
  if int(source[0]) + int(source[1]) != problem.n:
    raise ValueError("source and target original widths must agree")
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

  model = gp.Model("fixed_codebook_two_auxiliary")
  model.Params.OutputFlag = 0
  model.Params.Seed = args.seed
  model.Params.Threads = args.threads
  model.Params.MIPFocus = 1
  model.Params.IntegralityFocus = 1
  q0 = model.addMVar(q0_count, lb=-gp.GRB.INFINITY, name="q0")
  affine_a = model.addMVar(
    problem.n + 1, lb=-gp.GRB.INFINITY, name="affine_a"
  )
  affine_b = model.addMVar(
    problem.n + 1, lb=-gp.GRB.INFINITY, name="affine_b"
  )
  cross = model.addVar(lb=-gp.GRB.INFINITY, name="auxiliary_pair")
  colors = model.addMVar(
    (len(semantics), 4), vtype=gp.GRB.BINARY, name="color"
  )
  model.addConstr(colors.sum(axis=1) == 1)
  colors[0, 0].LB = 1.0
  q0.Start = np.asarray(source_coefficients, dtype=float)
  affine_a.Start = np.zeros(problem.n + 1)
  affine_b.Start = np.zeros(problem.n + 1)
  cross.Start = 0.0
  color_start = np.zeros((len(semantics), 4))
  color_start[:, 0] = 1.0
  colors.Start = color_start

  q0_variables = [q0[index].item() for index in range(q0_count)]
  affine_a_variables = [
    affine_a[index].item() for index in range(problem.n + 1)
  ]
  affine_b_variables = [
    affine_b[index].item() for index in range(problem.n + 1)
  ]

  def layer_expression(row, label):
    expression = gp.LinExpr(
      q0_features[row].tolist(), q0_variables
    )
    if label & 2:
      expression += gp.LinExpr(
        affine_features[row].tolist(), affine_a_variables
      )
    if label & 1:
      expression += gp.LinExpr(
        affine_features[row].tolist(), affine_b_variables
      )
    if label == 3:
      expression += cross
    return expression

  for group, row in enumerate(selected_rows):
    for label in range(4):
      model.addGenConstrIndicator(
        colors[group, label].item(),
        True,
        layer_expression(row, label),
        gp.GRB.EQUAL,
        0.0,
        name=f"selected_zero_{group}_{label}",
      )
  model.setObjective(0.0)

  active: set[int] = set()

  def add_rows(rows):
    new_rows = tuple(int(row) for row in rows if int(row) not in active)
    if not new_rows:
      return
    chosen = np.asarray(new_rows, dtype=np.int64)
    base = q0_features[chosen].astype(float) @ q0
    first = affine_features[chosen].astype(float) @ affine_a
    second = affine_features[chosen].astype(float) @ affine_b
    model.addConstr(base >= margins[chosen], name="layer_00")
    model.addConstr(
      base + second >= margins[chosen], name="layer_01"
    )
    model.addConstr(
      base + first >= margins[chosen], name="layer_10"
    )
    model.addConstr(
      base + first + second + cross >= margins[chosen],
      name="layer_11",
    )
    active.update(new_rows)

  stride = max(1, row_count // max(1, args.initial_rows))
  add_rows(range(0, row_count, stride))
  add_rows(selected_rows)
  deadline = time.monotonic() + args.timeout
  status = "timeout"
  values = None
  color_values = None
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
    first_values = affine_a.X.copy()
    second_values = affine_b.X.copy()
    cross_value = float(cross.X)
    color_values = np.argmax(colors.X, axis=1)
    base = q0_features @ q0_values
    first = affine_features @ first_values
    second = affine_features @ second_values
    energies = (base, base + second, base + first,
                base + first + second + cross_value)
    gaps = np.maximum.reduce(tuple(
      margins - energy for energy in energies
    ))
    new_rows = [
      int(row) for row in np.flatnonzero(gaps > 1e-7)
      if int(row) not in active
    ]
    if not new_rows:
      values = (q0_values, first_values, second_values, cross_value)
      status = "sat"
      break
    new_rows.sort(key=lambda row: gaps[row], reverse=True)
    add_rows(new_rows[:args.separation_batch])

  coefficients = ()
  witnesses = ()
  message = status
  if status == "sat":
    # Freeze the four-color codebook and exactify it with bounded integer
    # coefficients.  Every rational certificate has an integer scaling; the
    # bound is a recovery limit, never an impossibility claim.
    integer_model = gp.Model("fixed_two_auxiliary_integer_recovery")
    integer_model.Params.OutputFlag = 0
    integer_model.Params.Seed = args.seed
    integer_model.Params.Threads = args.threads
    integer_model.Params.MIPFocus = 1
    integer_model.Params.SolutionLimit = 1
    bound = args.integer_bound
    integer_q0 = integer_model.addMVar(
      q0_count, lb=-bound, ub=bound, vtype=gp.GRB.INTEGER, name="q0"
    )
    integer_first = integer_model.addMVar(
      problem.n + 1,
      lb=-bound,
      ub=bound,
      vtype=gp.GRB.INTEGER,
      name="affine_a",
    )
    integer_second = integer_model.addMVar(
      problem.n + 1,
      lb=-bound,
      ub=bound,
      vtype=gp.GRB.INTEGER,
      name="affine_b",
    )
    integer_cross = integer_model.addVar(
      lb=-bound, ub=bound, vtype=gp.GRB.INTEGER, name="auxiliary_pair"
    )
    q0_values, first_values, second_values, cross_value = values
    integer_q0.Start = np.rint(q0_values * 100)
    integer_first.Start = np.rint(first_values * 100)
    integer_second.Start = np.rint(second_values * 100)
    integer_cross.Start = round(cross_value * 100)
    if all(int(label) == 0 for label in color_values):
      integer_q0.Start = np.asarray(source_coefficients, dtype=float)
      integer_first.Start = np.zeros(problem.n + 1)
      integer_second.Start = np.zeros(problem.n + 1)
      integer_cross.Start = 0.0

    def integer_layer(row, label):
      expression = q0_features[row].astype(float) @ integer_q0
      if label & 2:
        expression += (
          affine_features[row].astype(float) @ integer_first
        )
      if label & 1:
        expression += (
          affine_features[row].astype(float) @ integer_second
        )
      if label == 3:
        expression += integer_cross
      return expression

    for group, row in enumerate(selected_rows):
      integer_model.addConstr(
        integer_layer(int(row), int(color_values[group])) == 0,
        name=f"selected_zero_{group}",
      )
    integer_active: set[int] = set()

    def add_integer_rows(rows):
      new_rows = tuple(
        int(row) for row in rows if int(row) not in integer_active
      )
      if not new_rows:
        return
      chosen = np.asarray(new_rows, dtype=np.int64)
      base = q0_features[chosen].astype(float) @ integer_q0
      first = affine_features[chosen].astype(float) @ integer_first
      second = affine_features[chosen].astype(float) @ integer_second
      integer_model.addConstr(base >= margins[chosen])
      integer_model.addConstr(base + second >= margins[chosen])
      integer_model.addConstr(base + first >= margins[chosen])
      integer_model.addConstr(
        base + first + second + integer_cross >= margins[chosen]
      )
      integer_active.update(new_rows)

    add_integer_rows(sorted(active))
    recovery_deadline = time.monotonic() + args.recovery_timeout
    integer_values = None
    while True:
      remaining = recovery_deadline - time.monotonic()
      if remaining <= 0:
        break
      integer_model.Params.TimeLimit = remaining
      integer_model.optimize()
      if integer_model.SolCount == 0:
        break
      recovered = (
        np.rint(integer_q0.X).astype(np.int64),
        np.rint(integer_first.X).astype(np.int64),
        np.rint(integer_second.X).astype(np.int64),
        int(round(integer_cross.X)),
      )
      recovered_q0, recovered_first, recovered_second, recovered_cross = (
        recovered
      )
      base = q0_features @ recovered_q0
      first = affine_features @ recovered_first
      second = affine_features @ recovered_second
      gaps = np.maximum.reduce((
        margins - base,
        margins - base - second,
        margins - base - first,
        margins - base - first - second - recovered_cross,
      ))
      new_rows = [
        int(row) for row in np.flatnonzero(gaps > 0)
        if int(row) not in integer_active
      ]
      if not new_rows:
        integer_values = recovered
        break
      new_rows.sort(key=lambda row: gaps[row], reverse=True)
      add_integer_rows(new_rows[:args.separation_batch])
    integer_model.dispose()
    if integer_values is not None:
      candidate = assemble(*integer_values, problem.n)
      verified, message, witnesses = (
        verify_existential_modular_multiplication_qubo(
          problem, candidate, 2
        )
      )
      if verified:
        coefficients = primitive(candidate)
        verified, message, witnesses = (
          verify_existential_modular_multiplication_qubo(
            problem, coefficients, 2
          )
        )
    if not coefficients:
      status = "integer_recovery_timeout"
  model.dispose()
  payload = {
    "search": "fixed-codebook-two-auxiliary-colors",
    "source_modulus": args.source_modulus,
    "source_target": args.source_target,
    "choice_rank": args.choice_rank,
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "original_bits": problem.n,
    "auxiliary_bits": 2,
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
