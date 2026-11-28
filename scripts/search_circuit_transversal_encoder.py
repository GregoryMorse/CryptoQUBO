#!/usr/bin/env python3
"""Generate modular radices from low-cost exponent-coordinate circuits."""

from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.scan_modular_basis_pair_catalog import relation_rows, verify
from scripts.search_cyclic_shift_transversal import primitive_roots, word
from scripts.search_p23_compact_maxq2_radices import make_features, solve_fixed_forest


def circuit_library(order: int) -> tuple[tuple[int, ...], tuple[dict, ...]]:
  width = (order - 1).bit_length()
  inputs = tuple(
    tuple((value >> bit) & 1 for bit in range(width))
    for value in range(order)
  )
  functions: dict[tuple[int, ...], dict] = {}

  def add(values, family, expression, cost):
    values = tuple(map(int, values))
    if values in (tuple([0] * order), tuple([1] * order)):
      return
    record = {"family": family, "expression": expression, "cost": int(cost)}
    incumbent = functions.get(values)
    if incumbent is None or (record["cost"], expression) < (
        incumbent["cost"], incumbent["expression"]):
      functions[values] = record

  # Every affine parity on exponent bits; NOT is the free constant term.
  for mask in range(1, 1 << width):
    support = tuple(bit for bit in range(width) if mask & (1 << bit))
    values = [sum(row[bit] for bit in support) & 1 for row in inputs]
    cost = 0 if len(support) == 1 else math.ceil(math.log2(len(support)))
    add(values, "xor", "xor(" + ",".join(f"t{b}" for b in support) + ")", cost)
    add((1 - value for value in values), "xnor",
        "xnor(" + ",".join(f"t{b}" for b in support) + ")", cost)

  # Cubes are multi-input ANDs of literals.  Their complements are ORs; input
  # and output negations are free under the requested cost model.
  for pattern in itertools.product((-1, 0, 1), repeat=width):
    support = tuple(index for index, value in enumerate(pattern) if value)
    if not support:
      continue
    values = [int(all(row[index] == (pattern[index] == 1)
                      for index in support)) for row in inputs]
    literals = [f"t{i}" if pattern[i] == 1 else f"~t{i}" for i in support]
    cost = 0 if len(support) == 1 else math.ceil(math.log2(len(support)))
    add(values, "and", "and(" + ",".join(literals) + ")", cost)
    add((1 - value for value in values), "or",
        "or(" + ",".join("~" + lit if not lit.startswith("~")
                          else lit[1:] for lit in literals) + ")", cost)

  # Symmetric threshold coordinates provide compact carry-like state tests.
  for threshold in range(1, width + 1):
    values = [int(sum(row) >= threshold) for row in inputs]
    add(values, "threshold", f"popcount(t)>={threshold}",
        math.ceil(math.log2(width)))
    add((1 - value for value in values), "threshold_not",
        f"popcount(t)<{threshold}", math.ceil(math.log2(width)))

  ordered = sorted(functions.items(), key=lambda item: (
    item[1]["cost"], item[1]["family"], item[1]["expression"], item[0]
  ))
  return tuple(values for values, _ in ordered), tuple(meta for _, meta in ordered)


def atomic_json(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("prime", type=int)
  parser.add_argument("--width", type=int, default=6)
  parser.add_argument("--root", type=int)
  parser.add_argument("--coefficient-bound", type=int, default=2)
  parser.add_argument("--wall-time", type=float, default=600.0)
  parser.add_argument("--encoder-timeout", type=float, default=15.0)
  parser.add_argument("--separator-timeout", type=float, default=2.0)
  parser.add_argument("--max-encoders", type=int, default=1000)
  parser.add_argument("--seed", type=int, default=20260812)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  prime = args.prime
  order = prime - 1
  roots = primitive_roots(prime)
  if args.root is not None:
    roots = (args.root,)
  library, metadata = circuit_library(order)
  values = np.asarray(library, dtype=np.int8).T
  costs = np.asarray([row["cost"] for row in metadata], dtype=np.int64)

  import gurobipy as gp
  from gurobipy import GRB
  env = gp.Env(empty=True)
  env.setParam("OutputFlag", 0)
  env.setParam("Threads", 1)
  env.start()
  cube_bits, features = make_features(2 * args.width)
  started = time.monotonic()
  tried = separator_unsat = separator_timeout = 0
  best = None
  try:
    for root in roots:
      if time.monotonic() - started >= args.wall_time:
        break
      model = gp.Model(env=env)
      model.Params.OutputFlag = 0
      model.Params.Threads = 1
      model.Params.Presolve = 2
      model.Params.MIPFocus = 1
      model.Params.Seed = args.seed + root
      chosen = model.addVars(len(library), vtype=GRB.BINARY, name="chosen")
      weight = model.addVars(
        len(library), lb=0, ub=prime - 1, vtype=GRB.INTEGER, name="weight",
      )
      model.addConstr(chosen.sum() == args.width)
      for index in range(len(library)):
        model.addConstr(weight[index] >= chosen[index])
        model.addConstr(weight[index] <= (prime - 1) * chosen[index])
      carry = model.addVars(
        order, lb=0, ub=args.width - 1, vtype=GRB.INTEGER, name="carry",
      )
      targets = tuple(pow(root, exponent, prime) for exponent in range(order))
      for exponent in range(order):
        model.addConstr(
          gp.quicksum(int(values[exponent, index]) * weight[index]
                      for index in range(len(library)))
          == targets[exponent] + prime * carry[exponent]
        )
      model.setObjective(
        gp.quicksum(int(costs[index]) * chosen[index]
                    for index in range(len(library))),
        GRB.MINIMIZE,
      )

      while tried < args.max_encoders:
        remaining = args.wall_time - (time.monotonic() - started)
        if remaining <= 0:
          break
        model.Params.TimeLimit = min(args.encoder_timeout, remaining)
        model.optimize()
        if not model.SolCount:
          break
        selected = tuple(index for index in range(len(library))
                         if chosen[index].X > 0.5)
        radix = tuple(int(round(weight[index].X)) for index in selected)
        code = values[:, selected]
        tried += 1
        model.addConstr(gp.quicksum(chosen[index] for index in selected)
                        <= args.width - 1)
        representatives = tuple(
          word(code[exponent])
          + (word(code[(-exponent) % order]) << args.width)
          for exponent in range(order)
        )
        valid_rows, groups = relation_rows(
          prime, radix, radix, "product", 1, cube_bits,
        )
        status, coefficients, seconds = solve_fixed_forest(
          env, features, valid_rows, representatives,
          coefficient_bound=args.coefficient_bound,
          timeout=min(args.separator_timeout, remaining),
          seed=args.seed + tried,
        )
        if status == "unsat":
          separator_unsat += 1
        elif status == "timeout":
          separator_timeout += 1
        else:
          if not verify(features, valid_rows, groups, coefficients):
            raise RuntimeError("candidate failed exhaustive verification")
          best = {
            "status": "sat", "prime": prime, "target": 1,
            "primitive_root": root, "width": args.width,
            "left_basis": list(radix), "right_basis": list(radix),
            "coordinate_circuits": [metadata[index] for index in selected],
            "zero_rows": list(representatives), "coefficients": coefficients,
            "variables": 2 * args.width, "auxiliary_variables": 0,
            "max_abs_coefficient": max(map(abs, coefficients)),
            "verified": True, "encoders_tried": tried,
            "separator_seconds": seconds,
            "elapsed_seconds": time.monotonic() - started,
          }
          atomic_json(args.output, best)
          print(json.dumps(best, indent=2), flush=True)
          return
        if tried <= 10 or tried % 25 == 0:
          print(f"tried={tried} unsat={separator_unsat} "
                f"timeout={separator_timeout} cost={sum(costs[list(selected)])}",
                flush=True)
      model.dispose()
  finally:
    env.dispose()

  payload = best or {
    "status": "not_found", "prime": prime, "width": args.width,
    "coefficient_bound": args.coefficient_bound,
    "library_size": len(library), "encoders_tried": tried,
    "separator_unsat": separator_unsat,
    "separator_timeout": separator_timeout, "verified": False,
    "elapsed_seconds": time.monotonic() - started,
  }
  atomic_json(args.output, payload)
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
