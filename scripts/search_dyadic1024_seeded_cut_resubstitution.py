#!/usr/bin/env python3
"""Seeded local cut-resubstitution for the 24-variable dyadic inverse chart.

The verified modulus-1024 chart uses nine raw odd-word bits and six majority
states.  One run removes a selected pair of states, retains the other four,
enumerates every distinct zero-hidden-auxiliary AND/OR or majority/minority
output over the raw and retained signals, and asks whether one replacement
state plus refitted affine weights spans the inverse table modulo 1024.

This is a bounded one-cut resubstitution problem, not global circuit MaxSAT.
All SAT incumbents are exhaustively verified on the 512 odd residues.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import time


EXPONENT = 10
MODULUS = 1 << EXPONENT
WIDTH = EXPONENT - 1
ROWS = 1 << WIDTH
SEED_SPECS = (
  ("majority", (0, 2, 3), False),
  ("majority", (0, 1, 3), False),
  ("majority", (0, 1, 5), False),
  ("majority", (0, 1, 4), False),
  ("majority", (0, 1, 2), True),
  ("majority", (0, 2, 4), False),
)


def _raw_column(bit: int) -> bytes:
  return bytes((row >> bit) & 1 for row in range(ROWS))


def _majority(columns: tuple[bytes, ...]) -> bytes:
  return bytes(sum(column[row] for column in columns) >= 2 for row in range(ROWS))


def seed_columns() -> tuple[bytes, ...]:
  raw = tuple(_raw_column(bit) for bit in range(WIDTH))
  result = []
  for _kind, inputs, inverted in SEED_SPECS:
    values = _majority(tuple(raw[index] for index in inputs))
    if inverted:
      values = bytes(1 - value for value in values)
    result.append(values)
  return tuple(result)


def _canonical_output(values: bytes) -> tuple[bytes, bool]:
  complement = bytes(1 - value for value in values)
  return (values, False) if values <= complement else (complement, True)


def candidate_pool(retained: tuple[int, ...]) -> tuple[tuple[bytes, dict], ...]:
  raw = tuple(_raw_column(bit) for bit in range(WIDTH))
  seed = seed_columns()
  signals = raw + tuple(seed[index] for index in retained)
  names = tuple(f"x{bit}" for bit in range(WIDTH)) + tuple(
    f"s{index}" for index in retained
  )
  existing = set(signals)
  candidates: dict[bytes, dict] = {}

  for first, second in itertools.combinations(range(len(signals)), 2):
    for phases in range(4):
      values = bytes(
        (signals[first][row] ^ (phases & 1))
        & (signals[second][row] ^ ((phases >> 1) & 1))
        for row in range(ROWS)
      )
      column, output_inverted = _canonical_output(values)
      if column in existing or column in candidates:
        continue
      candidates[column] = {
        "cell": "and_or",
        "inputs": [names[first], names[second]],
        "input_complements": [bool(phases & 1), bool(phases & 2)],
        "output_complement": output_inverted,
        "direct_maxQ": 3,
      }

  for selected in itertools.combinations(range(len(signals)), 3):
    for phases in range(8):
      columns = tuple(signals[index] for index in selected)
      values = bytes(
        sum(
          columns[position][row] ^ ((phases >> position) & 1)
          for position in range(3)
        ) >= 2
        for row in range(ROWS)
      )
      column, output_inverted = _canonical_output(values)
      if column in existing or column in candidates:
        continue
      candidates[column] = {
        "cell": "majority_minority",
        "inputs": [names[index] for index in selected],
        "input_complements": [bool(phases & (1 << bit)) for bit in range(3)],
        "output_complement": output_inverted,
        "direct_maxQ": 3,
      }
  return tuple(candidates.items())


def solve(
    removed: tuple[int, int], timeout: float, threads: int, seed: int,
) -> dict:
  import gurobipy as gp

  retained = tuple(index for index in range(6) if index not in removed)
  seeds = seed_columns()
  candidates = candidate_pool(retained)
  targets = tuple(pow(1 + 2 * row, -1, MODULUS) for row in range(ROWS))
  model = gp.Model(f"dyadic1024_cut_remove_{removed[0]}_{removed[1]}")
  model.Params.OutputFlag = 0
  model.Params.TimeLimit = timeout
  model.Params.Threads = threads
  model.Params.Seed = seed
  model.Params.MIPFocus = 1
  model.Params.Symmetry = 2
  model.Params.PreSparsify = 1
  half = MODULUS // 2
  offset = model.addVar(lb=-half, ub=half, vtype=gp.GRB.INTEGER, name="offset")
  raw_weight = model.addVars(
    WIDTH, lb=-half, ub=half, vtype=gp.GRB.INTEGER, name="raw"
  )
  retained_weight = model.addVars(
    len(retained), lb=-half, ub=half, vtype=gp.GRB.INTEGER, name="retained"
  )
  selected = model.addVars(len(candidates), vtype=gp.GRB.BINARY, name="selected")
  replacement_weight = model.addVars(
    len(candidates), lb=-half, ub=half,
    vtype=gp.GRB.INTEGER, name="replacement",
  )
  quotient = model.addVars(
    ROWS, lb=-20, ub=20, vtype=gp.GRB.INTEGER, name="quotient"
  )
  for index in range(len(candidates)):
    model.addConstr(replacement_weight[index] <= half * selected[index])
    model.addConstr(replacement_weight[index] >= -half * selected[index])
  model.addConstr(selected.sum() == 1)
  for row in range(ROWS):
    model.addConstr(
      offset
      + gp.quicksum(((row >> bit) & 1) * raw_weight[bit] for bit in range(WIDTH))
      + gp.quicksum(
        seeds[state][row] * retained_weight[local]
        for local, state in enumerate(retained)
      )
      + gp.quicksum(
        column[row] * replacement_weight[index]
        for index, (column, _metadata) in enumerate(candidates)
        if column[row]
      )
      - targets[row] == MODULUS * quotient[row]
    )
  model.setObjective(0.0)
  started = time.monotonic()
  model.optimize()
  elapsed = time.monotonic() - started
  status = (
    "unsat" if model.Status == gp.GRB.INFEASIBLE
    else "sat" if model.SolCount else "unknown"
  )
  result = {
    "format": "cryptoqubo.dyadic1024-seeded-cut-resubstitution.v1",
    "modulus": MODULUS,
    "removed_seed_states": list(removed),
    "retained_seed_states": list(retained),
    "candidate_columns": len(candidates),
    "status": status,
    "seconds": elapsed,
    "nodes": float(model.NodeCount),
    "objective_bound": float(model.ObjBound),
  }
  if model.SolCount:
    chosen = next(index for index in range(len(candidates)) if selected[index].X > 0.5)
    column, metadata = candidates[chosen]
    offset_value = int(round(offset.X)) % MODULUS
    raw_values = [int(round(raw_weight[index].X)) % MODULUS for index in range(WIDTH)]
    retained_values = [
      int(round(retained_weight[index].X)) % MODULUS
      for index in range(len(retained))
    ]
    replacement_value = int(round(replacement_weight[chosen].X)) % MODULUS
    verified = all(
      (
        offset_value
        + sum(((row >> bit) & 1) * raw_values[bit] for bit in range(WIDTH))
        + sum(seeds[state][row] * retained_values[local]
              for local, state in enumerate(retained))
        + column[row] * replacement_value
      ) % MODULUS == targets[row]
      for row in range(ROWS)
    )
    result.update({
      "verified": verified,
      "total_chart_variables": 2 * WIDTH + len(retained) + 1,
      "left_offset": offset_value,
      "raw_weights": raw_values,
      "retained_weights": retained_values,
      "replacement_weight": replacement_value,
      "replacement": metadata,
      "replacement_truth_hex": bytes(column).hex(),
    })
    if not verified:
      raise AssertionError("saved cut replacement failed exhaustive verification")
  model.dispose()
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--removed", required=True, help="two comma-separated seed indices")
  parser.add_argument("--timeout", type=float, default=600.0)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  removed = tuple(sorted(map(int, args.removed.split(","))))
  if len(removed) != 2 or len(set(removed)) != 2 or not all(0 <= i < 6 for i in removed):
    raise ValueError("--removed must name two distinct indices in 0..5")
  result = solve(removed, args.timeout, args.threads, args.seed)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: result.get(key) for key in (
    "removed_seed_states", "candidate_columns", "status", "verified",
    "total_chart_variables", "seconds", "nodes",
  )}))


if __name__ == "__main__":
  main()
