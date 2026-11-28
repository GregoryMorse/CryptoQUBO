#!/usr/bin/env python3
"""Selector-free exact integer QUBO search for one affine dyadic decoder.

For every input semantic the fixed decoder supplies a nonempty set of valid
state labels.  All row energies are constrained to be nonnegative integers,
invalid labels receive unit margin, and a valid fiber of cardinality ``r``
gets ``sum(E) <= r-1``.  This last inequality is exactly equivalent to at
least one valid label having zero energy, with no representative selectors.
"""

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

from scripts.search_dyadic_fixed_decoder_transversal import _decoder_labels  # noqa: E402
from scripts.search_dyadic_free_state_decoder_benders import _integerize, _problem  # noqa: E402
from compiler.atom_qubo import qubo_features  # noqa: E402
from scripts.search_dyadic_majority_cut_rewrites import _build_verified_source  # noqa: E402


def _relation_problem(state_count: int):
  if state_count == 5:
    bits, features, packed, _packed_to_row, targets, _warm, _fixed = _problem(10, 5)
    return bits, features, packed, targets, None
  if state_count != 6:
    raise ValueError("audited relation state counts are five and six")
  _exponent, _offset, source = _build_verified_source(10)
  inputs = tuple(signal for signal in source if signal.kind == "input")
  width = len(inputs) + state_count
  cube = np.arange(1 << width, dtype=np.uint32)
  bits = ((cube[:, None] >> np.arange(
    width - 1, -1, -1, dtype=np.uint32,
  )) & 1).astype(np.int8)
  features = sparse.csr_matrix(
    np.asarray([qubo_features(tuple(map(int, row))) for row in bits], dtype=np.int8)
  )
  packed = tuple(sum(
    ((signal.column >> row) & 1) << (len(inputs) - 1 - index)
    for index, signal in enumerate(inputs)
  ) for row in range(1 << len(inputs)))
  targets = tuple(pow(1 + 2 * row, -1, 1 << 10)
                  for row in range(1 << len(inputs)))
  states = tuple(signal for signal in source if signal.kind != "input")
  warm_words = tuple(sum(
    ((signal.column >> row) & 1) << (state_count - 1 - index)
    for index, signal in enumerate(states)
  ) for row in range(1 << len(inputs)))
  return bits, features, packed, targets, warm_words


def search(decoder: dict, bound: int, timeout: float, threads: int,
           seed: int, formulation: str = "grouped",
           continuous_coefficients: bool = False) -> dict:
  import gurobipy as gp
  from gurobipy import GRB

  started = time.monotonic()
  state_count = len(decoder["state_weights"])
  bits, features, packed, targets, built_in_warm_words = _relation_problem(state_count)
  labels = _decoder_labels(
    int(decoder["offset"]), tuple(map(int, decoder["input_weights"])),
    tuple(map(int, decoder["state_weights"])), packed, targets,
  )
  margins = np.ones(len(bits), dtype=np.float64)
  for row, valid in enumerate(labels):
    start = packed[row] << state_count
    for word in valid:
      margins[start | word] = 0.0

  if formulation not in ("grouped", "selectors"):
    raise ValueError("formulation must be grouped or selectors")
  model = gp.Model(f"dyadic-fixed-decoder-{formulation}-integer")
  model.Params.OutputFlag = 0
  model.Params.Threads = max(1, threads)
  model.Params.TimeLimit = timeout
  model.Params.Seed = seed
  model.Params.IntegralityFocus = 1
  model.Params.MIPFocus = 1
  model.Params.Symmetry = 2
  q = model.addMVar(
    features.shape[1], lb=-bound, ub=bound,
    vtype=(GRB.CONTINUOUS if continuous_coefficients else GRB.INTEGER), name="q",
  )
  model.addMConstr(features, q, GRB.GREATER_EQUAL, margins, name="global")
  warm_words = decoder.get("state_words", built_in_warm_words)
  warm_coefficients = None
  if warm_words is not None:
    warm_words = tuple(map(int, warm_words))
    if len(warm_words) != len(labels) or any(
        word not in labels[row] for row, word in enumerate(warm_words)):
      warm_words = None
    else:
      indices = [(packed[row] << state_count) | warm_words[row]
                 for row in range(len(labels))]
      fixed = linprog(
        np.zeros(features.shape[1]), A_ub=-features, b_ub=-margins,
        A_eq=features[indices], b_eq=np.zeros(len(indices)),
        bounds=[(-bound, bound)] * features.shape[1], method="highs",
      )
      if fixed.status == 0:
        warm_coefficients = (
          fixed.x if continuous_coefficients else np.asarray(_integerize(fixed.x))
        )
        if np.max(np.abs(warm_coefficients)) <= bound:
          q.Start = warm_coefficients
        else:
          warm_coefficients = None
  selectors = {}
  for row, valid in enumerate(labels):
    indices = np.asarray([(packed[row] << state_count) | word for word in valid],
                         dtype=int)
    if formulation == "grouped":
      summed = np.asarray(features[indices].sum(axis=0)).reshape(-1)
      model.addConstr(summed @ q <= len(valid) - 1,
                      name=f"semantic_zero_{row}")
    else:
      for word, index in zip(valid, indices):
        selector = model.addVar(vtype=GRB.BINARY, name=f"select_{row}_{word}")
        selectors[row, word] = selector
        if warm_words is not None:
          selector.Start = int(word == warm_words[row])
        raw = np.asarray(features[index].toarray()).reshape(-1)
        expression = gp.quicksum(
          int(value) * q[position]
          for position, value in enumerate(raw) if value
        )
        model.addGenConstrIndicator(
          selector, True, expression == 0, name=f"selected_zero_{row}_{word}"
        )
      model.addConstr(gp.quicksum(selectors[row, word] for word in valid) == 1,
                      name=f"select_one_{row}")
  model.setObjective(0.0)
  model.optimize()
  status_names = {
    GRB.OPTIMAL: "sat",
    GRB.INFEASIBLE: "unsat_within_bound",
    GRB.TIME_LIMIT: "timeout",
    GRB.MEM_LIMIT: "memory_limit",
    GRB.INTERRUPTED: "interrupted",
  }
  status = status_names.get(model.Status, f"gurobi_{model.Status}")
  coefficients = None
  witnesses = None
  verified = False
  if model.SolCount:
    coefficients = (
      _integerize(q.X) if continuous_coefficients
      else tuple(int(round(value)) for value in q.X)
    )
    energies = np.asarray(features @ np.asarray(coefficients)).reshape(-1)
    if np.any(energies < margins):
      raise AssertionError("grouped-integer incumbent violates a row margin")
    witnesses = []
    for row, valid in enumerate(labels):
      zero = [word for word in valid
              if energies[(packed[row] << state_count) | word] == 0]
      if not zero:
        raise AssertionError(f"semantic {row} has no zero-energy label")
      witnesses.append(zero[0])
    verified = True
    status = "sat"
  node_count = float(model.NodeCount)
  objective_bound = float(model.ObjBound) if model.SolCount else None
  model.dispose()
  cardinalities = tuple(map(len, labels))
  return {
    "format": "cryptoqubo.dyadic-fixed-decoder-grouped-integer.v1",
    "status": status,
    "verified": verified,
    "coefficient_bound": bound,
    "formulation": formulation,
    "continuous_coefficients": continuous_coefficients,
    "offset": int(decoder["offset"]),
    "input_weights": list(map(int, decoder["input_weights"])),
    "state_weights": list(map(int, decoder["state_weights"])),
    "relation_variables": bits.shape[1],
    "total_radix_variables": 2 * 9 + state_count,
    "valid_label_cardinality_min": min(cardinalities),
    "valid_label_cardinality_max": max(cardinalities),
    "valid_label_cardinality_mean": sum(cardinalities) / len(cardinalities),
    "ambiguous_semantics": sum(value > 1 for value in cardinalities),
    "warm_chart_supplied": warm_words is not None,
    "warm_separator_feasible_within_bound": warm_coefficients is not None,
    "coefficients": list(coefficients) if coefficients else None,
    "selected_words": witnesses,
    "maximum_absolute_coefficient": (
      max(map(abs, coefficients)) if coefficients else None
    ),
    "nnz": (sum(value != 0 for value in coefficients)
            if coefficients else None),
    "nodes": node_count,
    "objective_bound": objective_bound,
    "elapsed_seconds": time.monotonic() - started,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("decoder", type=Path)
  parser.add_argument("--bound", type=int, default=64)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--threads", type=int, default=2)
  parser.add_argument("--seed", type=int, default=20260818)
  parser.add_argument("--formulation", choices=("grouped", "selectors"),
                      default="grouped")
  parser.add_argument("--continuous-coefficients", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(
    json.loads(args.decoder.read_text(encoding="utf-8")),
    args.bound, args.timeout, args.threads, args.seed, args.formulation,
    args.continuous_coefficients,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "total_radix_variables",
    "maximum_absolute_coefficient", "nnz", "nodes", "elapsed_seconds",
  )}))


if __name__ == "__main__":
  main()
