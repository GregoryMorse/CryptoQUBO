#!/usr/bin/env python3
"""Exact redundant-representative QUBO search for one affine dyadic decoder."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np
from scipy import sparse
from scipy.optimize import linprog


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import qubo_features  # noqa: E402
from scripts.search_dyadic_free_state_decoder_benders import (  # noqa: E402
  _integerize,
  _problem,
)


def _decoder_labels(offset, input_weights, state_weights, packed, targets):
  input_count = len(input_weights)
  state_count = len(state_weights)
  modulus = 1 << 10
  labels = []
  for row, input_word in enumerate(packed):
    base = offset + sum(
      ((input_word >> (input_count - 1 - bit)) & 1) * input_weights[bit]
      for bit in range(input_count)
    )
    valid = tuple(
      word for word in range(1 << state_count)
      if (base + sum(
        ((word >> (state_count - 1 - state)) & 1) * state_weights[state]
        for state in range(state_count)
      )) % modulus == targets[row]
    )
    if not valid:
      raise ValueError(f"decoder misses semantic row {row}")
    labels.append(valid)
  return tuple(labels)


def _margins(packed, labels, state_count):
  margins = np.ones(1 << (9 + state_count), dtype=np.float64)
  for row, valid in enumerate(labels):
    start = packed[row] << state_count
    for word in valid:
      margins[start | word] = 0.0
  return margins


def _partial_infeasible(features, margins, packed, selected, state_count, rows):
  indices = [(packed[row] << state_count) | selected[row] for row in rows]
  result = linprog(
    np.zeros(features.shape[1]), A_ub=-features, b_ub=-margins,
    A_eq=features[indices], b_eq=np.zeros(len(indices)),
    bounds=[(None, None)] * features.shape[1], method="highs",
  )
  return result.status == 2


def _shrink(features, margins, packed, selected, state_count, core, deadline):
  rows = list(core)
  block = max(1, len(rows) // 2)
  while block > 1 and time.monotonic() < deadline:
    position = 0
    while position < len(rows) and time.monotonic() < deadline:
      trial = rows[:position] + rows[position + block:]
      if trial and _partial_infeasible(
          features, margins, packed, selected, state_count, trial):
        rows = trial
      else:
        position += block
    block //= 2
  for position in range(len(rows) - 1, -1, -1):
    if time.monotonic() >= deadline:
      break
    trial = rows[:position] + rows[position + 1:]
    if trial and _partial_infeasible(
        features, margins, packed, selected, state_count, trial):
      rows = trial
  return tuple(rows)


def _oracle(bits, features, margins, packed, selected, state_count, timeout,
            selected_rows=None):
  import gurobipy as gp
  from gurobipy import GRB
  rows = tuple(range(len(selected))) if selected_rows is None else tuple(selected_rows)
  model = gp.Model("fixed-decoder-transversal-oracle")
  model.Params.OutputFlag = 0
  model.Params.Threads = 1
  model.Params.TimeLimit = max(0.01, timeout)
  model.Params.DualReductions = 0
  model.Params.InfUnbdInfo = 1
  q = model.addMVar(features.shape[1], lb=-GRB.INFINITY, name="q")
  model.addMConstr(features, q, GRB.GREATER_EQUAL, margins)
  constraints = []
  for row in rows:
    index = (packed[row] << state_count) | selected[row]
    raw = features[index].toarray()[0]
    constraints.append(model.addConstr(gp.quicksum(
      int(value) * q[position] for position, value in enumerate(raw) if value
    ) == 0, name=f"selected_{row}"))
  model.setObjective(0.0)
  model.optimize()
  if model.SolCount:
    coefficients = _integerize(q.X)
    model.dispose()
    return "sat", coefficients, ()
  if model.Status != GRB.INFEASIBLE:
    model.dispose()
    return "unknown", None, ()
  core = tuple(row for row, constraint in zip(rows, constraints)
               if abs(float(constraint.FarkasDual)) > 1e-9)
  model.dispose()
  if not core or not _partial_infeasible(
      features, margins, packed, selected, state_count, core):
    core = rows
  return "infeasible", None, core


def search(offset, input_weights, state_weights, timeout, maximum_iterations,
           threads=1, seed=20260818, shrink_seconds=2.0):
  import gurobipy as gp
  from gurobipy import GRB
  started = time.monotonic()
  deadline = started + timeout
  bits, features, packed, _inverse, targets, _warm, _fixed = _problem(10, 5)
  state_count = len(state_weights)
  labels = _decoder_labels(
    offset, tuple(input_weights), tuple(state_weights), packed, targets,
  )
  margins = _margins(packed, labels, state_count)
  master = gp.Model("fixed-decoder-transversal-master")
  master.Params.OutputFlag = 0
  master.Params.Threads = max(1, threads)
  master.Params.Seed = seed
  choose = {
    (row, word): master.addVar(vtype=GRB.BINARY, name=f"y_{row}_{word}")
    for row, valid in enumerate(labels) for word in valid
  }
  for row, valid in enumerate(labels):
    master.addConstr(gp.quicksum(choose[row, word] for word in valid) == 1)
  master.setObjective(0.0)
  cuts = []
  result = None
  termination = "time/iteration bound"
  for _iteration in range(maximum_iterations):
    remaining = deadline - time.monotonic()
    if remaining <= 0:
      break
    master.Params.TimeLimit = remaining
    master.optimize()
    if not master.SolCount:
      termination = ("master infeasible" if master.Status == GRB.INFEASIBLE
                     else "master unknown")
      break
    selected = tuple(max(valid, key=lambda word: choose[row, word].X)
                     for row, valid in enumerate(labels))
    status, coefficients, core = _oracle(
      bits, features, margins, packed, selected, state_count,
      deadline - time.monotonic(),
    )
    if status == "unknown":
      termination = "oracle unknown"
      break
    if status == "sat":
      energies = np.asarray(features @ np.asarray(coefficients)).reshape(-1)
      if np.any(energies < margins):
        raise AssertionError("invalid rows violate the exact margin")
      if any(energies[(packed[row] << state_count) | selected[row]] != 0
             for row in range(len(labels))):
        raise AssertionError("selected semantic representative is not zero")
      result = {
        "selected_words": list(selected),
        "coefficients": list(coefficients),
        "maximum_absolute_coefficient": max(map(abs, coefficients)),
        "nnz": sum(value != 0 for value in coefficients),
        "total_radix_variables": 23,
      }
      termination = "verified redundant-decoder transversal found"
      break
    original = core
    core = _shrink(
      features, margins, packed, selected, state_count, core,
      min(deadline, time.monotonic() + shrink_seconds),
    )
    if not _partial_infeasible(
        features, margins, packed, selected, state_count, core):
      core = original
    master.addConstr(gp.quicksum(choose[row, selected[row]] for row in core)
                     <= len(core) - 1)
    cuts.append({"rows": list(core), "words": [selected[row] for row in core]})
  master.dispose()
  cardinalities = [len(valid) for valid in labels]
  return {
    "format": "cryptoqubo.dyadic-fixed-decoder-transversal.v1",
    "status": "sat" if result else (
      "infeasible" if termination == "master infeasible" else "unknown"
    ),
    "verified": result is not None,
    "offset": offset,
    "input_weights": list(input_weights),
    "state_weights": list(state_weights),
    "valid_label_cardinality_min": min(cardinalities),
    "valid_label_cardinality_max": max(cardinalities),
    "valid_label_cardinality_mean": sum(cardinalities) / len(cardinalities),
    "ambiguous_semantics": sum(value > 1 for value in cardinalities),
    "candidates": len(cuts) + int(result is not None),
    "cuts": cuts,
    "termination": termination,
    "elapsed_seconds": time.monotonic() - started,
    "result": result,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("decoder", type=Path)
  parser.add_argument("--timeout", type=float, default=60.0)
  parser.add_argument("--maximum-iterations", type=int, default=1000)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=20260818)
  parser.add_argument("--shrink-seconds", type=float, default=2.0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  decoder = json.loads(args.decoder.read_text(encoding="utf-8"))
  payload = search(
    int(decoder["offset"]), tuple(decoder["input_weights"]),
    tuple(decoder["state_weights"]), args.timeout, args.maximum_iterations,
    args.threads, args.seed, args.shrink_seconds,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "ambiguous_semantics", "candidates",
    "termination", "elapsed_seconds",
  )}))


if __name__ == "__main__":
  main()
