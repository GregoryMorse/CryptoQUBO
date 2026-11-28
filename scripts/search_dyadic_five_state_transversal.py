#!/usr/bin/env python3
"""Jointly choose the two-way fibers of the compact r=10 dyadic decoder.

Merging the two equal-weight top states by XOR leaves five radix states and a
23-variable local leaf.  The resulting radix has exactly two valid output
labels for every one of the 512 input semantics.  This MILP chooses one label
per fiber while fitting a globally nonnegative quadratic separator.  Invalid
labels have unit margin; the unchosen valid label need only be nonnegative.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import itertools
import json
from math import gcd, lcm
from pathlib import Path
import sys
import time

import numpy as np
from scipy import sparse


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import qubo_features  # noqa: E402
from scripts.derive_dyadic_compact_state_lift import (  # noqa: E402
  solve_modular_affine_weights,
)
from scripts.derive_dyadic_quadratic_gate_lift import Signal  # noqa: E402
from scripts.search_dyadic_majority_cut_rewrites import (  # noqa: E402
  _build_verified_source,
)


def _integerize(values, maximum_denominator=1_000_000):
  fractions = [Fraction(float(value)).limit_denominator(maximum_denominator)
               for value in values]
  denominator = 1
  for value in fractions:
    denominator = lcm(denominator, value.denominator)
  integers = [value.numerator * (denominator // value.denominator)
              for value in fractions]
  divisor = 0
  for value in integers:
    divisor = gcd(divisor, abs(value))
  if not divisor:
    raise ValueError("zero QUBO")
  return tuple(value // divisor for value in integers)


def _energy(coefficients, bits):
  return sum(c * f for c, f in zip(coefficients, qubo_features(tuple(bits))))


def search(args) -> dict:
  import gurobipy as gp
  from gurobipy import GRB

  started = time.monotonic()
  _exponent, _source_offset, source = _build_verified_source(10)
  inputs = tuple(signal for signal in source if signal.kind == "input")
  output_columns = tuple(source[index].column for index in (6, 8, 10, 11)) + (
    source[13].column ^ source[14].column,
  )
  outputs = tuple(
    Signal(f"state_{index}", column, 0, "joint_state")
    for index, column in enumerate(output_columns)
  )
  decoder = solve_modular_affine_weights(10, [*inputs, *outputs])
  if decoder is None:
    raise AssertionError("five-state decoder disappeared")
  offset, weights = decoder
  input_count, output_count = len(inputs), len(outputs)
  width = input_count + output_count
  modulus = 1 << 10
  cube = np.arange(1 << width, dtype=np.uint32)
  bits = ((cube[:, None] >> np.arange(
    width - 1, -1, -1, dtype=np.uint32,
  )) & 1).astype(np.int8)
  feature_columns = [np.ones(len(bits), dtype=np.int8)]
  feature_columns.extend(bits[:, index] for index in range(width))
  feature_columns.extend(
    bits[:, first] * bits[:, second]
    for first in range(width)
    for second in range(first + 1, width)
  )
  features = sparse.csr_matrix(np.column_stack(feature_columns))
  coefficient_count = features.shape[1]
  margins = np.empty(len(bits), dtype=np.float64)
  valid_labels = []
  chosen_labels = []
  packed_inputs = []
  for row in range(1 << input_count):
    input_bits = tuple((signal.column >> row) & 1 for signal in inputs)
    packed_input = sum(
      bit << (input_count - 1 - index)
      for index, bit in enumerate(input_bits)
    )
    packed_inputs.append(packed_input)
    target = pow(1 + 2 * row, -1, modulus)
    labels = []
    for label in range(1 << output_count):
      output_bits = tuple(
        (label >> (output_count - 1 - index)) & 1
        for index in range(output_count)
      )
      represented = (
        offset + sum(bit * weight for bit, weight in zip(
          (*input_bits, *output_bits), weights,
        ))
      ) % modulus
      index = (packed_input << output_count) | label
      margins[index] = 0 if represented == target else 1
      if represented == target:
        labels.append(label)
    if len(labels) != 2:
      raise AssertionError(f"semantic {row} has {len(labels)} valid labels")
    valid_labels.append(tuple(labels))
    inherited = sum(
      ((column >> row) & 1) << (output_count - 1 - index)
      for index, column in enumerate(output_columns)
    )
    if inherited not in labels:
      raise AssertionError("inherited decoder chart is not valid")
    chosen_labels.append(inherited)

  model = gp.Model("dyadic-five-state-transversal")
  model.Params.OutputFlag = 0
  model.Params.Threads = args.threads
  model.Params.TimeLimit = args.timeout
  model.Params.Seed = args.seed
  model.Params.MIPFocus = 1
  q = model.addMVar(coefficient_count, lb=-GRB.INFINITY, name="q")
  model.addMConstr(features, q, GRB.GREATER_EQUAL, margins)
  choice = model.addVars(1 << input_count, vtype=GRB.BINARY, name="choice")
  if args.group_by_label_pair:
    grouped_rows = {}
    for row, pair in enumerate(valid_labels):
      grouped_rows.setdefault(tuple(pair), []).append(row)
    for group_index, rows in enumerate(grouped_rows.values()):
      for row in rows[1:]:
        model.addConstr(
          choice[row] == choice[rows[0]],
          name=f"label_pair_group_{group_index}_{row}",
        )
  for row, labels in enumerate(valid_labels):
    expressions = []
    for label in labels:
      index = (packed_inputs[row] << output_count) | label
      raw = qubo_features(tuple(map(int, bits[index])))
      expressions.append(gp.quicksum(
        value * q[position]
        for position, value in enumerate(raw) if value
      ))
    model.addGenConstrIndicator(choice[row], False, expressions[0] == 0)
    model.addGenConstrIndicator(choice[row], True, expressions[1] == 0)
    choice[row].Start = int(chosen_labels[row] == labels[1])
  model.setObjective(0.0)
  model.optimize()
  metadata = {
    "status_code": int(model.Status), "solution_count": int(model.SolCount),
    "runtime_seconds": float(model.Runtime), "node_count": float(model.NodeCount),
  }
  if not model.SolCount:
    status = "infeasible" if model.Status == GRB.INFEASIBLE else "unknown"
    model.dispose()
    return {
      "format": "cryptoqubo.dyadic-five-state-transversal.v1",
      "status": status, "verified": False, "variables": 23,
      "valid_labels_per_semantic": 2, "solver": metadata,
      "group_by_label_pair": bool(args.group_by_label_pair),
      "elapsed_seconds": time.monotonic() - started,
    }
  coefficients = _integerize(q.X)
  labels = tuple(
    valid_labels[row][int(round(choice[row].X))]
    for row in range(1 << input_count)
  )
  # Complete exact audit of nonnegativity/margins and selected zeros.
  for index, bit_row in enumerate(bits):
    if _energy(coefficients, bit_row) < int(margins[index]):
      raise AssertionError("integerized QUBO violates a complete-cube margin")
  for row, label in enumerate(labels):
    if _energy(
        coefficients, bits[(packed_inputs[row] << output_count) | label],
    ) != 0:
      raise AssertionError("selected fiber label is not exactly zero")
  payload = {
    "format": "cryptoqubo.dyadic-five-state-transversal.v1",
    "status": "sat", "verified": True, "variables": 23,
    "input_count": input_count, "output_count": output_count,
    "valid_labels_per_semantic": 2,
    "group_by_label_pair": bool(args.group_by_label_pair),
    "decoder_offset": offset, "decoder_weights": list(weights),
    "selected_labels": list(labels), "coefficients": list(coefficients),
    "maximum_absolute_coefficient": max(map(abs, coefficients)),
    "nnz": sum(value != 0 for value in coefficients),
    "solver": metadata, "elapsed_seconds": time.monotonic() - started,
  }
  model.dispose()
  return payload


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--timeout", type=float, default=600)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--seed", type=int, default=20260818)
  parser.add_argument("--group-by-label-pair", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(args)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload.get(key) for key in (
    "status", "verified", "variables", "maximum_absolute_coefficient",
    "nnz", "elapsed_seconds",
  )}))


if __name__ == "__main__":
  main()
