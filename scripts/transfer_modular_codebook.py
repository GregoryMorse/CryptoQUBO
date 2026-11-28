#!/usr/bin/env python3
"""Transfer a verified catalog ground-state geometry to a new radix."""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import random
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  qubo_energy,
  synthesize_existential_modular_multiplication_qubo_scipy,
  verify_existential_modular_multiplication_qubo,
)


def separated_fixed_codebook_lp(
    problem: ExistentialModularMultiplicationProblem,
    codebook,
    *,
    timeout: float,
    initial_rows: int = 4096,
    batch_size: int = 8192,
):
  """Solve one fixed codebook with bounded-memory exact row separation."""
  import numpy as np
  from scipy.optimize import linprog

  deadline = time.monotonic() + timeout
  row_count = 1 << problem.n
  raw = np.arange(row_count, dtype=np.uint64)
  shifts = np.arange(problem.n - 1, -1, -1, dtype=np.uint64)
  bits = ((raw[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  feature_count = problem.n * (problem.n + 1) // 2 + 1
  features = np.empty((row_count, feature_count), dtype=np.int8)
  features[:, :problem.n] = bits
  column = problem.n
  for first in range(problem.n):
    for second in range(first + 1, problem.n):
      features[:, column] = bits[:, first] * bits[:, second]
      column += 1
  features[:, column] = 1
  split = len(problem.left_basis)
  left = (
    bits[:, :split]
    @ np.asarray(problem.left_basis, dtype=np.int64)
  ) % problem.modulus
  right = (
    bits[:, split:]
    @ np.asarray(problem.right_basis, dtype=np.int64)
  ) % problem.modulus
  valid = left * right % problem.modulus == problem.target
  thresholds = (~valid).astype(float)

  def feature_of(word):
    values = list(map(int, word))
    return np.asarray((
      *values,
      *(
        values[first] * values[second]
        for first in range(problem.n)
        for second in range(first + 1, problem.n)
      ),
      1,
    ), dtype=float)

  zero_features = np.asarray([
    feature_of(codebook[semantic]) for semantic in sorted(codebook)
  ])
  stride = max(1, row_count // initial_rows)
  active = set(range(0, row_count, stride))
  result = None
  while True:
    remaining = deadline - time.monotonic()
    if remaining <= 0:
      return None, "timeout"
    selected = np.asarray(sorted(active), dtype=int)
    result = linprog(
      np.zeros(feature_count),
      A_ub=-features[selected].astype(float),
      b_ub=-thresholds[selected],
      A_eq=zero_features,
      b_eq=np.zeros(len(zero_features)),
      bounds=(None, None),
      method="highs",
      options={"time_limit": remaining},
    )
    if result.status == 2:
      return None, "unsat"
    if result.x is None:
      return None, "timeout"
    gaps = thresholds - features @ result.x
    violated = np.flatnonzero(gaps > 1e-7)
    new_rows = [
      int(row) for row in violated if int(row) not in active
    ]
    if not new_rows:
      return tuple(map(float, result.x)), "sat"
    new_rows.sort(key=lambda row: gaps[row], reverse=True)
    active.update(new_rows[:batch_size])


def gurobi_separated_fixed_codebook_lp(
    problem: ExistentialModularMultiplicationProblem,
    codebook,
    *,
    timeout: float,
    initial_rows: int = 4096,
    batch_size: int = 8192,
):
  """Persistent Gurobi version of the separated fixed-codebook LP."""
  import gurobipy as gp
  import numpy as np

  deadline = time.monotonic() + timeout
  row_count = 1 << problem.n
  raw = np.arange(row_count, dtype=np.uint64)
  shifts = np.arange(problem.n - 1, -1, -1, dtype=np.uint64)
  bits = ((raw[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  feature_count = problem.n * (problem.n + 1) // 2 + 1
  features = np.empty((row_count, feature_count), dtype=np.int8)
  features[:, :problem.n] = bits
  column = problem.n
  for first in range(problem.n):
    for second in range(first + 1, problem.n):
      features[:, column] = bits[:, first] * bits[:, second]
      column += 1
  features[:, column] = 1
  split = len(problem.left_basis)
  left = (
    bits[:, :split]
    @ np.asarray(problem.left_basis, dtype=np.int64)
  ) % problem.modulus
  right = (
    bits[:, split:]
    @ np.asarray(problem.right_basis, dtype=np.int64)
  ) % problem.modulus
  valid = left * right % problem.modulus == problem.target
  thresholds = (~valid).astype(float)

  def feature_of(word):
    values = list(map(int, word))
    return np.asarray((
      *values,
      *(
        values[first] * values[second]
        for first in range(problem.n)
        for second in range(first + 1, problem.n)
      ),
      1,
    ), dtype=float)

  zero_features = np.asarray([
    feature_of(codebook[semantic]) for semantic in sorted(codebook)
  ])
  model = gp.Model("transferred_fixed_codebook")
  model.Params.OutputFlag = 0
  model.Params.Method = 1
  model.Params.LPWarmStart = 2
  model.Params.Threads = 2
  coefficients = model.addMVar(
    feature_count, lb=-gp.GRB.INFINITY, name="coefficient"
  )
  model.addMConstr(
    zero_features,
    coefficients,
    gp.GRB.EQUAL,
    np.zeros(len(zero_features)),
    name="selected_zero",
  )
  stride = max(1, row_count // initial_rows)
  active = set(range(0, row_count, stride))

  def add_rows(rows):
    selected = np.asarray(tuple(rows), dtype=int)
    model.addMConstr(
      features[selected].astype(float),
      coefficients,
      gp.GRB.GREATER_EQUAL,
      thresholds[selected],
      name="global",
    )

  add_rows(sorted(active))
  while True:
    remaining = deadline - time.monotonic()
    if remaining <= 0:
      model.dispose()
      return None, "timeout"
    model.Params.TimeLimit = remaining
    model.optimize()
    if model.Status == gp.GRB.INFEASIBLE:
      model.dispose()
      return None, "unsat"
    if model.SolCount == 0:
      model.dispose()
      return None, "timeout"
    values = coefficients.X
    gaps = thresholds - features @ values
    violated = np.flatnonzero(gaps > 1e-7)
    new_rows = [
      int(row) for row in violated if int(row) not in active
    ]
    if not new_rows:
      result = tuple(map(float, values))
      model.dispose()
      return result, "sat"
    new_rows.sort(key=lambda row: gaps[row], reverse=True)
    batch = new_rows[:batch_size]
    active.update(batch)
    add_rows(batch)


def parse_basis(text: str) -> tuple[int, ...]:
  basis = tuple(int(value) for value in text.split(",") if value)
  if not basis:
    raise argparse.ArgumentTypeError("basis cannot be empty")
  return basis


def primitive_integer_coefficients(
    coefficients,
    denominator_limit: int = 1_000_000,
) -> tuple[int, ...]:
  rational = tuple(
    Fraction(float(value)).limit_denominator(denominator_limit)
    for value in coefficients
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


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--left-basis", type=parse_basis, required=True)
  parser.add_argument("--right-basis", type=parse_basis)
  parser.add_argument("--source-modulus", type=int, default=67)
  parser.add_argument(
    "--source-moduli",
    help=(
      "comma-separated same-width catalog sources; candidates are ordered "
      "by their mean within-fiber rank, avoiding coefficient-scale bias"
    ),
  )
  parser.add_argument("--source-target", type=int, default=1)
  parser.add_argument("--timeout", type=float, default=600.0)
  parser.add_argument("--choice-rank", type=int, default=0)
  parser.add_argument(
    "--top-k",
    type=int,
    default=1,
    help="sample each semantic witness from its K source-energy best rows",
  )
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument(
    "--backend",
    choices=("gurobi-separated", "separated", "legacy-scipy"),
    default="gurobi-separated",
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  right_basis = args.right_basis or args.left_basis
  problem = ExistentialModularMultiplicationProblem(
    args.modulus, args.target, args.left_basis, right_basis
  )

  cache = load_modular_cache()
  source_moduli = (
    tuple(int(value) for value in args.source_moduli.split(",") if value)
    if args.source_moduli else (args.source_modulus,)
  )
  sources = tuple(
    cache[(modulus, args.source_target % modulus, False)]
    for modulus in source_moduli
  )
  if any(
      int(source[0]) + int(source[1]) != problem.n or source[7]
      for source in sources
  ):
    raise ValueError(
      "sources and target must have equal original width and zero auxiliaries"
    )
  source_coefficients = tuple(tuple(source[6]) for source in sources)
  groups = problem.semantic_groups()
  if args.choice_rank < 0 or args.top_k < 1:
    raise ValueError("choice rank must be nonnegative and top-k positive")
  generator = random.Random(args.seed)
  codebook = {}
  for semantic in sorted(groups):
    rows = groups[semantic]
    rank_sums = {row: 0.0 for row in rows}
    for coefficients in source_coefficients:
      ordered = sorted(
        rows,
        key=lambda row: (
          qubo_energy(coefficients, row, ()),
          sum(row),
          row,
        ),
      )
      denominator = max(1, len(ordered) - 1)
      for rank, row in enumerate(ordered):
        rank_sums[row] += rank / denominator
    ranked = sorted(rows, key=lambda row: (
      rank_sums[row] / len(source_coefficients),
      sum(row),
      row,
    ))
    if args.top_k == 1:
      choice = min(args.choice_rank, len(ranked) - 1)
    else:
      choice = generator.randrange(min(args.top_k, len(ranked)))
    codebook[semantic] = ranked[choice]
  source_energies = tuple(
    sum(
      qubo_energy(coefficients, row, ())
      for coefficients in source_coefficients
    ) / len(source_coefficients)
    for row in codebook.values()
  )
  if args.backend == "gurobi-separated":
    raw_coefficients, status = gurobi_separated_fixed_codebook_lp(
      problem, codebook, timeout=args.timeout
    )
    message = "persistent Gurobi separated fixed-codebook LP"
  elif args.backend == "separated":
    raw_coefficients, status = separated_fixed_codebook_lp(
      problem, codebook, timeout=args.timeout
    )
    message = "separated fixed-codebook LP"
  else:
    result = synthesize_existential_modular_multiplication_qubo_scipy(
      problem,
      coefficient_bound=None,
      timeout=args.timeout,
      fixed_codebook=codebook,
    )
    raw_coefficients = result.coefficients
    status = result.status
    message = result.message
  coefficients = ()
  witnesses = ()
  if raw_coefficients:
    proposed = primitive_integer_coefficients(raw_coefficients)
    verified, verified_message, verified_witnesses = (
      verify_existential_modular_multiplication_qubo(
        problem, proposed, 0
      )
    )
    if verified:
      coefficients = proposed
      status = "sat"
      message = verified_message
      witnesses = verified_witnesses
    else:
      status = "rational_reconstruction_failure"
      message = verified_message

  payload = {
    "search": "catalog-ground-state-codebook-transfer",
    "source_modulus": args.source_modulus,
    "source_moduli": list(source_moduli),
    "source_target": args.source_target,
    "choice_rank": args.choice_rank,
    "top_k": args.top_k,
    "seed": args.seed,
    "modulus": args.modulus,
    "target": args.target % args.modulus,
    "left_basis": list(args.left_basis),
    "right_basis": list(right_basis),
    "original_bits": problem.n,
    "auxiliary_bits": 0,
    "status": status,
    "message": message,
    "source_energy_summary": {
      "minimum": min(source_energies),
      "maximum": max(source_energies),
      "sum": sum(source_energies),
    },
    "coefficients": list(coefficients),
    "zero_witnesses": list(witnesses),
  }
  serialized = json.dumps(payload, indent=2) + "\n"
  if args.output is None:
    print(serialized, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(serialized, encoding="utf-8")
    print(json.dumps({
      "status": status,
      "source_energy_summary": payload["source_energy_summary"],
      "coefficient_count": len(coefficients),
      "output": str(args.output),
    }))


if __name__ == "__main__":
  main()
