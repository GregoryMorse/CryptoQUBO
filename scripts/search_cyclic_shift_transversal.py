#!/usr/bin/env python3
"""Search cyclic shift-register transversals for compact max-Q2 leaves.

For a prime p, a primitive root g, and width m, find a cyclic Boolean word b
and nonzero radix W such that the length-m window x_t satisfies

    W . x_t = g**t (mod p).

Then (x_t, x_-t) is a complete inverse-product transversal for the symmetric
radix (W,W).  Each generated encoder is passed to the exact bounded-integer
QUBO separator and every SAT result is exhaustively verified.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import random
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.scan_modular_basis_pair_catalog import relation_rows, verify
from scripts.search_p23_compact_maxq2_radices import (
  make_features,
  solve_fixed_forest,
)


def primitive_roots(prime: int) -> tuple[int, ...]:
  units = set(range(1, prime))
  return tuple(
    value for value in range(2, prime)
    if {pow(value, exponent, prime) for exponent in range(prime - 1)} == units
  )


def subset_residues(prime: int, weights: tuple[int, ...]) -> set[int]:
  residues = {0}
  for weight in weights:
    residues |= {(value + weight) % prime for value in tuple(residues)}
  return residues


def rank_mod(matrix: np.ndarray, prime: int) -> int:
  values = np.asarray(matrix, dtype=np.int64).copy() % prime
  row = 0
  for column in range(values.shape[1]):
    pivot = next(
      (index for index in range(row, values.shape[0])
       if values[index, column] % prime),
      None,
    )
    if pivot is None:
      continue
    values[[row, pivot]] = values[[pivot, row]]
    values[row] = values[row] * pow(int(values[row, column]), -1, prime) % prime
    for index in range(values.shape[0]):
      if index != row and values[index, column]:
        values[index] = (
          values[index] - values[index, column] * values[row]
        ) % prime
    row += 1
  return row


def windows(sequence: tuple[int, ...], width: int) -> np.ndarray:
  order = len(sequence)
  return np.asarray([
    [sequence[(exponent + offset) % order] for offset in range(width)]
    for exponent in range(order)
  ], dtype=np.int8)


def word(bits: np.ndarray) -> int:
  return sum(int(bit) << index for index, bit in enumerate(bits))


def atomic_json(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("prime", type=int)
  parser.add_argument("--width", type=int, default=6)
  parser.add_argument("--coefficient-bound", type=int, default=2)
  parser.add_argument("--wall-time", type=float, default=600.0)
  parser.add_argument("--separator-timeout", type=float, default=2.0)
  parser.add_argument("--max-encoders", type=int, default=0)
  parser.add_argument("--seed", type=int, default=20260812)
  parser.add_argument("--root", type=int)
  parser.add_argument("--feasibility", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  prime = args.prime
  order = prime - 1
  roots = primitive_roots(prime)
  if not roots:
    parser.error("modulus must be prime")
  if args.root is not None:
    if args.root not in roots:
      parser.error("--root must be primitive")
    roots = (args.root,)

  import gurobipy as gp
  from gurobipy import GRB

  env = gp.Env(empty=True)
  env.setParam("OutputFlag", 0)
  env.setParam("Threads", 1)
  env.start()
  bits, features = make_features(2 * args.width)
  rng = random.Random(args.seed)
  started = time.monotonic()
  tried = 0
  full_coverage = 0
  rank_rejected = 0
  separator_unsat = 0
  separator_timeout = 0
  best = None

  try:
    for root in roots:
      remaining = args.wall_time - (time.monotonic() - started)
      if remaining <= 0:
        break
      model = gp.Model(env=env)
      model.Params.OutputFlag = 0
      model.Params.Threads = 1
      model.Params.Presolve = 2
      model.Params.MIPFocus = 1
      model.Params.Seed = args.seed + root
      sequence = model.addVars(order, vtype=GRB.BINARY, name="b")
      weights = model.addVars(
        args.width, lb=1, ub=prime - 1, vtype=GRB.INTEGER, name="w",
      )
      products = model.addVars(
        order, args.width, lb=0, ub=prime - 1,
        vtype=GRB.INTEGER, name="wb",
      )
      carries = model.addVars(
        order, lb=0, ub=args.width - 1, vtype=GRB.INTEGER, name="carry",
      )
      # Rotation/scaling makes b_0=1 WLOG.
      model.addConstr(sequence[0] == 1)
      targets = tuple(pow(root, exponent, prime) for exponent in range(order))
      for exponent in range(order):
        for offset in range(args.width):
          bit = sequence[(exponent + offset) % order]
          product = products[exponent, offset]
          weight = weights[offset]
          model.addConstr(product <= weight)
          model.addConstr(product <= (prime - 1) * bit)
          model.addConstr(product >= weight - (prime - 1) * (1 - bit))
        model.addConstr(
          gp.quicksum(products[exponent, offset]
                      for offset in range(args.width))
          == targets[exponent] + prime * carries[exponent]
        )
      # Prefer low-transition sequences, which tend to have cheaper feedback.
      transitions = model.addVars(order, vtype=GRB.BINARY, name="transition")
      for index in range(order):
        nxt = (index + 1) % order
        model.addConstr(transitions[index] >= sequence[index] - sequence[nxt])
        model.addConstr(transitions[index] >= sequence[nxt] - sequence[index])
        model.addConstr(transitions[index] <= sequence[index] + sequence[nxt])
        model.addConstr(transitions[index] <= 2 - sequence[index] - sequence[nxt])
      # A tiny randomized tie-breaker diversifies roots/seeds without changing
      # the primary transition objective.
      if args.feasibility:
        model.Params.SolutionLimit = 1
        model.setObjective(0.0, GRB.MINIMIZE)
      else:
        model.setObjective(
          1000 * transitions.sum()
          + gp.quicksum(rng.randrange(1, 50) * sequence[index]
                        for index in range(order)),
          GRB.MINIMIZE,
        )

      while True:
        remaining = args.wall_time - (time.monotonic() - started)
        if remaining <= 0 or (args.max_encoders and tried >= args.max_encoders):
          break
        model.Params.TimeLimit = min(remaining, 30.0)
        model.optimize()
        if not model.SolCount:
          break
        seq = tuple(int(round(sequence[index].X)) for index in range(order))
        radix = tuple(int(round(weights[index].X))
                      for index in range(args.width))
        code = windows(seq, args.width)
        tried += 1
        # Ban this Boolean orbit.  Full-rank code matrices uniquely determine
        # the weights, so no useful labeling is lost.
        model.addConstr(
          gp.quicksum((1 - sequence[index]) if seq[index]
                      else sequence[index] for index in range(order)) >= 1
        )
        if rank_mod(code, prime) < args.width:
          rank_rejected += 1
          continue
        if subset_residues(prime, radix) != set(range(prime)):
          continue
        full_coverage += 1
        representatives = tuple(
          word(code[exponent])
          + (word(code[(-exponent) % order]) << args.width)
          for exponent in range(order)
        )
        valid_rows, groups = relation_rows(
          prime, radix, radix, "product", 1, bits,
        )
        status, coefficients, seconds = solve_fixed_forest(
          env, features, valid_rows, representatives,
          coefficient_bound=args.coefficient_bound,
          timeout=min(args.separator_timeout, max(0.01, remaining)),
          seed=args.seed + tried,
        )
        if status == "unsat":
          separator_unsat += 1
        elif status == "timeout":
          separator_timeout += 1
        elif status == "sat":
          if not verify(features, valid_rows, groups, coefficients):
            raise RuntimeError("separator certificate failed exhaustive verify")
          best = {
            "status": "sat",
            "prime": prime,
            "target": 1,
            "primitive_root": root,
            "width": args.width,
            "left_basis": list(radix),
            "right_basis": list(radix),
            "cyclic_sequence": list(seq),
            "zero_rows": list(representatives),
            "coefficients": coefficients,
            "variables": 2 * args.width,
            "auxiliary_variables": 0,
            "max_abs_coefficient": max(map(abs, coefficients)),
            "encoders_tried": tried,
            "verified": True,
            "elapsed_seconds": time.monotonic() - started,
            "separator_seconds": seconds,
          }
          atomic_json(args.output, best)
          print(json.dumps(best, indent=2), flush=True)
          return
        if tried <= 10 or tried % 100 == 0:
          print(
            f"tried={tried} coverage={full_coverage} "
            f"unsat={separator_unsat} timeout={separator_timeout}",
            flush=True,
          )
      model.dispose()
  finally:
    env.dispose()

  payload = best or {
    "status": "not_found",
    "prime": prime,
    "width": args.width,
    "coefficient_bound": args.coefficient_bound,
    "encoders_tried": tried,
    "full_coverage_encoders": full_coverage,
    "rank_rejected": rank_rejected,
    "separator_unsat": separator_unsat,
    "separator_timeout": separator_timeout,
    "verified": False,
    "elapsed_seconds": time.monotonic() - started,
  }
  atomic_json(args.output, payload)
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
