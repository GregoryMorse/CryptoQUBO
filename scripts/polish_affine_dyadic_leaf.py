#!/usr/bin/env python3
"""Bounded-coefficient CEGAR for the solver-free affine dyadic leaf."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  AffineModularMultiplicationProblem,
  direct_power_of_two_affine_unit_product_qubo,
  verify_affine_modular_multiplication_qubo,
)


def chart_zero_witness_words(chart: dict) -> tuple[int, ...]:
  """Reconstruct a chart's selected functional transversal."""
  if chart.get("zero_witness_words"):
    return tuple(map(int, chart["zero_witness_words"]))
  from scripts.enumerate_duplicated_output_q2_gadgets import function_value

  width = int(chart["right_width"])
  chosen = chart["chosen"]
  left_width = width + len(chosen)
  result = []
  for word in range(1 << width):
    state_by_index = {}
    values = []
    for item in chosen:
      if item.get("direct", True):
        inputs = tuple((word >> bit) & 1 for bit in item["inputs"])
      else:
        inputs = (
          *((word >> bit) & 1 for bit in item["inputs"]),
          state_by_index[item["selected_parent"]],
        )
      value = function_value(item["function_code"], inputs)
      values.append(value)
      state_by_index[item["index"]] = value
    encoded = word | (word << left_width)
    for state, value in enumerate(values):
      encoded |= value << (width + state)
    result.append(encoded)
  return tuple(result)


def problem_from_chart(chart: dict) -> AffineModularMultiplicationProblem:
  if not chart.get("verified") or chart.get("status") != "sat":
    raise ValueError("chart must be a verified SAT radix identity")
  return AffineModularMultiplicationProblem(
    int(chart["modulus"]), 1,
    int(chart["left_offset"]), tuple(map(int, chart["left_basis"])),
    int(chart["right_offset"]), tuple(map(int, chart["right_basis"])),
    _coverage_proved=True,
  )


def gauge_leaf(problem, encoding, mask):
  """Complement selected Boolean coordinates in an affine QUBO exactly."""
  width = problem.n
  coefficients = tuple(map(int, encoding.coefficients))
  linear = list(coefficients[:width])
  pairs = {}
  cursor = width
  for first in range(width):
    for second in range(first + 1, width):
      pairs[first, second] = coefficients[cursor]
      cursor += 1
  constant = coefficients[cursor]
  fixed = [(mask >> index) & 1 for index in range(width)]
  signs = [1 - 2 * bit for bit in fixed]
  transformed_constant = constant + sum(
    linear[index] * fixed[index] for index in range(width)
  ) + sum(
    value * fixed[first] * fixed[second]
    for (first, second), value in pairs.items()
  )
  transformed_linear = [
    signs[index] * (
      linear[index] + sum(
        pairs[min(index, other), max(index, other)] * fixed[other]
        for other in range(width) if other != index
      )
    )
    for index in range(width)
  ]
  transformed_pairs = {
    pair: value * signs[pair[0]] * signs[pair[1]]
    for pair, value in pairs.items()
  }
  transformed = [*transformed_linear]
  for first in range(width):
    for second in range(first + 1, width):
      transformed.append(transformed_pairs[first, second])
  transformed.append(transformed_constant)

  split = len(problem.left_basis)
  offsets = [problem.left_offset, problem.right_offset]
  bases = [list(problem.left_basis), list(problem.right_basis)]
  for side, start in ((0, 0), (1, split)):
    for local, weight in enumerate(tuple(bases[side])):
      index = start + local
      if fixed[index]:
        offsets[side] = (offsets[side] + weight) % problem.modulus
        bases[side][local] = (-weight) % problem.modulus or problem.modulus
  gauged_problem = AffineModularMultiplicationProblem(
    problem.modulus, problem.target,
    offsets[0], tuple(bases[0]), offsets[1], tuple(bases[1]),
    _coverage_proved=True,
  )
  gauged_witnesses = tuple(
    (
      gauged_problem.residues(tuple(
        int(bit) ^ fixed[index] for index, bit in enumerate(original)
      )),
      tuple(int(bit) ^ fixed[index] for index, bit in enumerate(original)),
      auxiliary,
    )
    for _semantic, original, auxiliary in encoding.zero_witnesses
  )
  return gauged_problem, tuple(transformed), gauged_witnesses


def row_features(rows: np.ndarray, width: int) -> np.ndarray:
  rows = np.asarray(rows, dtype=np.uint32)
  bits = ((rows[:, None] >> np.arange(width)) & 1).astype(np.int8)
  first, second = np.triu_indices(width, 1)
  return np.concatenate((
    bits, bits[:, first] * bits[:, second],
    np.ones((len(rows), 1), dtype=np.int8),
  ), axis=1)


def energies(words: np.ndarray, coefficients, width: int) -> np.ndarray:
  coefficients = tuple(map(int, coefficients))
  result = np.full(len(words), coefficients[-1], dtype=np.int16)
  for index, value in enumerate(coefficients[:width]):
    if value:
      result += value * ((words >> index) & 1).astype(np.int16)
  position = width
  for first in range(width):
    for second in range(first + 1, width):
      value = coefficients[position]
      position += 1
      if value:
        result += value * (
          ((words >> first) & 1) & ((words >> second) & 1)
        ).astype(np.int16)
  return result


def margins(problem, words: np.ndarray) -> np.ndarray:
  left_width = len(problem.left_basis)
  left = np.full(len(words), problem.left_offset, dtype=np.int64)
  right = np.full(len(words), problem.right_offset, dtype=np.int64)
  for index, weight in enumerate(problem.left_basis):
    left += int(weight) * ((words >> index) & 1)
  for index, weight in enumerate(problem.right_basis):
    right += int(weight) * ((words >> (left_width + index)) & 1)
  valid = (left * right) % problem.modulus == problem.target
  return (~valid).astype(np.int8)


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("exponent", type=int)
  parser.add_argument("--bound", type=int, default=2)
  parser.add_argument("--timeout", type=float, default=600)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--batch", type=int, default=8192)
  parser.add_argument("--gauge", type=int, default=0)
  parser.add_argument("--constant-bound", type=int)
  parser.add_argument("--minimize-distance", action="store_true")
  parser.add_argument("--chart", type=Path)
  parser.add_argument("--scan-chunk", type=int, default=262144)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  import gurobipy as gp

  chart = None
  if args.chart:
    chart = json.loads(args.chart.read_text(encoding="utf-8"))
    if int(chart["exponent"]) != args.exponent:
      raise ValueError("chart exponent disagrees with command line")
    if args.gauge:
      raise ValueError("--gauge is not supported with an external chart")
    problem = problem_from_chart(chart)
    warm_coefficients = ()
    zero_rows = np.asarray(chart_zero_witness_words(chart), dtype=np.uint32)
  else:
    problem, incumbent = direct_power_of_two_affine_unit_product_qubo(
      args.exponent
    )
    warm_coefficients = tuple(map(int, incumbent.coefficients))
    zero_witnesses = incumbent.zero_witnesses
    if args.gauge:
      problem, warm_coefficients, zero_witnesses = gauge_leaf(
        problem, incumbent, args.gauge
      )
    zero_rows = np.asarray([
      sum(int(bit) << index for index, bit in enumerate(original))
      for _semantic, original, _auxiliary in zero_witnesses
    ], dtype=np.uint32)
  width = problem.n
  model = gp.Model("affine_dyadic_fixed_codebook")
  model.Params.OutputFlag = 0
  model.Params.Threads = args.threads
  model.Params.TimeLimit = args.timeout
  model.Params.MIPFocus = 1
  q = model.addMVar(
    width * (width + 1) // 2 + 1,
    lb=-args.bound, ub=args.bound, vtype=gp.GRB.INTEGER, name="q",
  )
  constant_bound = args.bound if args.constant_bound is None else args.constant_bound
  q[-1].LB = -constant_bound
  q[-1].UB = constant_bound
  model.addMConstr(
    row_features(zero_rows, width), q, gp.GRB.EQUAL,
    np.zeros(len(zero_rows)), name="zero",
  )
  clipped_warm = None
  if warm_coefficients:
    clipped_warm = np.clip(
      np.asarray(warm_coefficients, dtype=float),
      np.asarray([-args.bound] * (len(warm_coefficients) - 1) + [-constant_bound]),
      np.asarray([args.bound] * (len(warm_coefficients) - 1) + [constant_bound]),
    )
    if np.all(clipped_warm == np.asarray(warm_coefficients, dtype=float)):
      q.Start = clipped_warm
  if args.minimize_distance:
    if clipped_warm is None:
      raise ValueError("--minimize-distance requires a built-in incumbent")
    deviation = model.addMVar(len(warm_coefficients), lb=0, name="deviation")
    model.addConstr(deviation >= q - clipped_warm)
    model.addConstr(deviation >= clipped_warm - q)
    model.setObjective(deviation.sum(), gp.GRB.MINIMIZE)
  else:
    model.setObjective(0.0)
  active = set(map(int, zero_rows))
  started = time.monotonic()
  rounds = 0
  status = "unknown"
  coefficients = ()
  while time.monotonic() - started < args.timeout:
    model.Params.TimeLimit = max(0.01, args.timeout - (time.monotonic() - started))
    model.optimize()
    rounds += 1
    if model.Status == gp.GRB.INFEASIBLE:
      status = "fixed_codebook_unsat"
      break
    if not model.SolCount:
      break
    candidate = tuple(int(round(value)) for value in q.X)
    ordered = []
    for start in range(0, 1 << width, args.scan_chunk):
      words = np.arange(
        start, min(1 << width, start + args.scan_chunk), dtype=np.uint32,
      )
      gap = (
        margins(problem, words).astype(np.int16)
        - energies(words, candidate, width)
      )
      violated = np.flatnonzero(gap > 0)
      ordered.extend(sorted(
        (int(words[row]) for row in violated
         if int(words[row]) not in active),
        key=lambda row: (-int(gap[row - start]), row),
      )[:args.batch - len(ordered)])
      if len(ordered) >= args.batch:
        break
    if not ordered:
      coefficients = candidate
      status = "sat"
      break
    chosen = np.asarray(ordered, dtype=np.uint32)
    model.addMConstr(
      row_features(chosen, width), q, gp.GRB.GREATER_EQUAL,
      margins(problem, chosen).astype(float), name=f"cuts_{rounds}",
    )
    active.update(ordered)
  verified = False
  verification = "no certificate"
  if coefficients:
    verified, verification, _witnesses = (
      verify_affine_modular_multiplication_qubo(problem, coefficients)
    )
    if not verified:
      raise AssertionError(verification)
  payload = {
    "format": "cryptoqubo.affine-dyadic-fixed-codebook-polish.v1",
    "status": status, "exponent": args.exponent,
    "modulus": problem.modulus, "variables": width,
    "left_offset": problem.left_offset,
    "left_basis": list(problem.left_basis),
    "right_offset": problem.right_offset,
    "right_basis": list(problem.right_basis),
    "coefficient_bound": args.bound, "rounds": rounds,
    "constant_bound": constant_bound, "gauge": args.gauge,
    "minimize_distance": args.minimize_distance,
    "chart": str(args.chart) if args.chart else None,
    "scan_chunk": args.scan_chunk,
    "active_rows": len(active), "seconds": time.monotonic() - started,
    "verified": verified, "verification": verification,
    "coefficients": list(coefficients),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "modulus", "variables", "coefficient_bound", "rounds",
    "active_rows", "seconds", "verified",
  )}))
  model.dispose()


if __name__ == "__main__":
  main()
