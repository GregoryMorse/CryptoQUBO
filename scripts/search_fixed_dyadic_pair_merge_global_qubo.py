#!/usr/bin/env python3
"""Search a full 23-variable QUBO for the verified dyadic pair merge.

The local-cell architecture identifies the left semantic bits with their
right-radix copies before synthesis.  This stronger test keeps both sets of
coordinates and permits every cross-coupling.  For the exact cut-14 XOR merge
there are 512 required graph rows in a 23-variable cube.  A continuous LP is
solved by row generation; every non-graph assignment receives unit margin.
Any returned rational QUBO is integerized and exhaustively verified over all
``2**23`` assignments.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
from math import gcd, lcm
from pathlib import Path
import sys
import time

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import qubo_features  # noqa: E402
from scripts.analyze_dyadic_scalar_pair_merges import _column  # noqa: E402
from scripts.derive_dyadic_compact_state_lift import (  # noqa: E402
  solve_modular_affine_weights,
)
from scripts.derive_dyadic_quadratic_gate_lift import Signal, verify  # noqa: E402
from scripts.search_dyadic_quotient_module_cells import _compile_case  # noqa: E402


def _integerize(values, maximum_denominator=1_000_000):
  rationals = [Fraction(float(value)).limit_denominator(maximum_denominator)
               for value in values]
  denominator = 1
  for value in rationals:
    denominator = lcm(denominator, value.denominator)
  integers = [value.numerator * (denominator // value.denominator)
              for value in rationals]
  divisor = 0
  for value in integers:
    divisor = gcd(divisor, abs(value))
  if not divisor:
    raise ValueError("zero QUBO")
  return tuple(value // divisor for value in integers)


def _bits(indices: np.ndarray, width: int) -> np.ndarray:
  return ((indices[:, None] >> np.arange(
    width - 1, -1, -1, dtype=np.uint32,
  )) & 1).astype(np.int8)


def _energies(coefficients, bits):
  values = np.asarray(coefficients, dtype=np.float64)
  width = bits.shape[1]
  result = np.full(len(bits), values[0], dtype=np.float64)
  result += bits @ values[1:1 + width]
  position = 1 + width
  for first in range(width):
    active = bits[:, first]
    for second in range(first + 1, width):
      value = values[position]
      if abs(value) > 1e-14:
        result += value * active * bits[:, second]
      position += 1
  return result


def _row_index(bits) -> int:
  return sum(int(bit) << (len(bits) - 1 - index)
             for index, bit in enumerate(bits))


def search(args) -> dict:
  import gurobipy as gp
  from gurobipy import GRB

  started = time.monotonic()
  source, survivors, removed, _quotient, _syndrome, _full = _compile_case(
    args.exponent, 2, args.removal_index,
  )
  if args.removal_index != 14:
    raise ValueError("the audited Boolean pair merge currently exists at cut 14")
  rows = 1 << (args.exponent - 1)
  first, second = (source[index].column for index in removed)
  merged = _column(first, second, 6, rows)
  solution = solve_modular_affine_weights(
    args.exponent, [*survivors, Signal("xor_merge", merged, 0, "pair_merge")],
  )
  if solution is None:
    raise AssertionError("verified pair-merge decoder disappeared")
  offset, decoder_weights = solution
  updated = [
    Signal(signal.name, signal.column, weight, signal.kind,
           signal.inputs, signal.phases)
    for signal, weight in zip(
      [*survivors, Signal("xor_merge", merged, 0, "pair_merge")],
      decoder_weights,
    )
  ]
  verify(args.exponent, offset, updated)

  raw_inputs = tuple(signal for signal in survivors if signal.kind == "input")
  states = tuple(signal for signal in survivors if signal.kind != "input")
  width = len(raw_inputs) * 2 + len(states) + 1
  if width != 23:
    raise AssertionError(f"expected the 23-variable merge, got {width}")
  witnesses = []
  for row in range(rows):
    left = tuple((signal.column >> row) & 1 for signal in raw_inputs)
    right = left
    state_bits = tuple((signal.column >> row) & 1 for signal in states)
    z = (merged >> row) & 1
    witnesses.append(_row_index((*left, *right, *state_bits, z)))
  witness_set = set(witnesses)
  if len(witness_set) != rows:
    raise AssertionError("semantic graph rows are not distinct")

  coefficient_count = 1 + width + width * (width - 1) // 2
  model = gp.Model("fixed-dyadic-pair-merge-global-qubo")
  model.Params.OutputFlag = 0
  model.Params.Threads = args.threads
  q = tuple(model.addVar(lb=-GRB.INFINITY, name=f"q_{index}")
            for index in range(coefficient_count))

  def expression(index: int):
    features = qubo_features(tuple(map(int, _bits(
      np.asarray([index], dtype=np.uint32), width,
    )[0])))
    return gp.quicksum(value * q[position]
                       for position, value in enumerate(features) if value)

  for index in witnesses:
    model.addConstr(expression(index) == 0)
  decoder_vector = tuple(map(int, decoder_weights))

  def margins_for(bit_rows):
    if args.exact_graph:
      margins = np.ones(len(bit_rows), dtype=np.float64)
    else:
      left_word = bit_rows[:, :len(raw_inputs)].astype(np.int64) @ (
        1 << np.arange(len(raw_inputs), dtype=np.int64)
      )
      right = (
        int(offset)
        + bit_rows[:, len(raw_inputs):].astype(np.int64)
        @ np.asarray(decoder_vector, dtype=np.int64)
      ) % (1 << args.exponent)
      left = 1 + 2 * left_word
      margins = ((left * right) % (1 << args.exponent) != 1).astype(
        np.float64
      )
    return margins

  # Seed one genuinely invalid margin to remove scale degeneracy.
  first_invalid = next(
    index for index in range(1 << width)
    if margins_for(_bits(np.asarray([index], dtype=np.uint32), width))[0] == 1
  )
  active = {first_invalid}
  model.addConstr(expression(first_invalid) >= 1)
  model.setObjective(0.0)

  iterations = 0
  scanned_rows = 0
  coefficients = None
  termination = "time/iteration bound"
  for iterations in range(1, args.maximum_iterations + 1):
    remaining = args.timeout - (time.monotonic() - started)
    if remaining <= 0:
      break
    model.Params.TimeLimit = max(0.01, remaining)
    model.optimize()
    if model.Status == GRB.INFEASIBLE:
      termination = "exact LP infeasible"
      break
    if not model.SolCount:
      termination = "LP stopped without incumbent"
      break
    floating = tuple(value.X for value in q)
    worst: list[tuple[float, int]] = []
    import heapq
    scanned_rows = 0
    for start in range(0, 1 << width, args.chunk_size):
      stop = min(1 << width, start + args.chunk_size)
      indices = np.arange(start, stop, dtype=np.uint32)
      bit_rows = _bits(indices, width)
      energies = _energies(floating, bit_rows)
      deficits = margins_for(bit_rows) - energies
      for witness in witnesses:
        if start <= witness < stop:
          deficits[witness - start] = 0.0
      violating = np.flatnonzero(deficits > 1e-7)
      scanned_rows += len(indices)
      for local in violating:
        index = start + int(local)
        if index in active:
          continue
        item = (float(deficits[local]), index)
        if len(worst) < args.cut_batch_size:
          heapq.heappush(worst, item)
        elif item > worst[0]:
          heapq.heapreplace(worst, item)
    if worst:
      for _deficit, index in worst:
        active.add(index)
        model.addConstr(expression(index) >= 1)
      model.update()
      continue
    candidate = _integerize(floating)
    exact_ok = True
    for start in range(0, 1 << width, args.chunk_size):
      stop = min(1 << width, start + args.chunk_size)
      indices = np.arange(start, stop, dtype=np.uint32)
      bit_rows = _bits(indices, width)
      energies = _energies(candidate, bit_rows)
      margins = margins_for(bit_rows)
      for witness in witnesses:
        if start <= witness < stop:
          if abs(energies[witness - start]) > 0:
            exact_ok = False
      if np.min(energies - margins) < 0:
        exact_ok = False
      if not exact_ok:
        break
    if exact_ok:
      coefficients = candidate
      termination = "exhaustively verified full-cube QUBO"
      break
    termination = "rational reconstruction failed exact audit"
    break
  model.dispose()
  return {
    "format": "cryptoqubo.fixed-dyadic-pair-merge-global-qubo.v1",
    "status": "sat" if coefficients else (
      "infeasible" if termination == "exact LP infeasible" else "unknown"
    ),
    "verified": coefficients is not None,
    "exponent": args.exponent, "removal_index": args.removal_index,
    "removed_names": [source[index].name for index in removed],
    "variables": width, "semantic_rows": rows,
    "exact_graph_mode": args.exact_graph,
    "decoder_offset": offset, "decoder_weights": list(decoder_weights),
    "iterations": iterations, "active_invalid_rows": len(active),
    "scanned_rows_last_iteration": scanned_rows,
    "coefficients": list(coefficients) if coefficients else None,
    "maximum_absolute_coefficient": (
      max(map(abs, coefficients)) if coefficients else None
    ),
    "nnz": (sum(value != 0 for value in coefficients)
            if coefficients else None),
    "elapsed_seconds": time.monotonic() - started,
    "termination": termination,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--exponent", type=int, default=10)
  parser.add_argument("--removal-index", type=int, default=14)
  parser.add_argument("--timeout", type=float, default=600)
  parser.add_argument("--maximum-iterations", type=int, default=1000)
  parser.add_argument("--cut-batch-size", type=int, default=4096)
  parser.add_argument("--chunk-size", type=int, default=262144)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--exact-graph", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(args)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "variables", "iterations",
    "active_invalid_rows", "maximum_absolute_coefficient", "nnz",
    "elapsed_seconds", "termination",
  )}))


if __name__ == "__main__":
  main()
