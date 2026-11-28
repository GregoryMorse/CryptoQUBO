#!/usr/bin/env python3
"""Rank-screen tower-derived witnesses for a direct ``modinv_gf2_8`` QUBO."""

from __future__ import annotations

import argparse
from itertools import combinations, product
import json
from pathlib import Path

from compiler.atom_qubo import qubo_coefficient_count, qubo_features
from compiler.gf2_inversion_qubo import (
  modinv_gf2_8_gadget_witness_trace,
  modinv_gf2_8_permutation,
  modinv_gf2_8_quadratic_trade_auxiliary,
  modinv_gf2_8_tower_trace,
)
from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo


def _bits(value: int, width: int) -> tuple[int, ...]:
  return tuple((value >> shift) & 1 for shift in reversed(range(width)))


def _rank_gf2(rows: list[tuple[int, ...]]) -> int:
  """Bit-packed rank over GF(2), a rigorous lower bound on rational rank."""

  pivots: dict[int, int] = {}
  for source in rows:
    row = sum(int(value) << index for index, value in enumerate(source))
    while row:
      pivot = row.bit_length() - 1
      if pivot not in pivots:
        pivots[pivot] = row
        break
      row ^= pivots[pivot]
  return len(pivots)


def _tower_columns(
    include_trade_anf: bool,
    include_gadget_witnesses: bool = False,
) -> tuple[tuple[str, tuple[int, ...]], ...]:
  names = tuple(
    f"{group}{index}"
    for group in ("product", "inverse_input", "inverse_output")
    for index in range(4)
  )
  values = [[] for _ in names]
  for semantic in product((0, 1), repeat=16):
    trace = sum(modinv_gf2_8_tower_trace(semantic[:8]), ())
    for column, bit in zip(values, trace):
      column.append(bit)
  result = tuple((name, tuple(column)) for name, column in zip(names, values))
  if include_gadget_witnesses:
    gadget_values = [[] for _ in range(19)]
    for semantic in product((0, 1), repeat=16):
      trace = modinv_gf2_8_gadget_witness_trace(semantic[:8])
      for column, bit in zip(gadget_values, trace):
        column.append(bit)
    result += tuple(
      (f"gadget_witness{index}", tuple(column))
      for index, column in enumerate(gadget_values)
    )
  if include_trade_anf:
    result += ((
      "quadratic_trade_anf",
      tuple(
        modinv_gf2_8_quadratic_trade_auxiliary(semantic)
        for semantic in product((0, 1), repeat=16)
      ),
    ),)
  return result


def _passes_false_fiber_probe(
    true_rows: tuple[tuple[int, ...], ...],
    selected_columns: tuple[tuple[int, ...], ...],
    permutation: tuple[int, ...],
) -> bool:
  """Test positivity on every auxiliary label of one false semantic row."""

  import gurobipy as gp
  from gurobipy import GRB

  width = len(selected_columns)
  dimension = qubo_coefficient_count(16 + width)
  model = gp.Model("modinv8-tower-single-false-probe")
  model.Params.OutputFlag = 0
  coefficients = [
    model.addVar(lb=-GRB.INFINITY) for _ in range(dimension)
  ]
  for input_value, semantic in enumerate(true_rows):
    semantic_index = (input_value << 8) | permutation[input_value]
    auxiliary = tuple(
      column[semantic_index] for column in selected_columns
    )
    features = qubo_features(semantic + auxiliary)
    model.addConstr(gp.quicksum(
      coefficient for coefficient, feature in zip(coefficients, features)
      if feature
    ) == 0)
  # Input zero and incorrect output one.  Every auxiliary label is invalid.
  for auxiliary in product((0, 1), repeat=width):
    false_features = qubo_features((0,) * 15 + (1,) + auxiliary)
    model.addConstr(gp.quicksum(
      coefficient
      for coefficient, feature in zip(coefficients, false_features)
      if feature
    ) >= 1)
  model.optimize()
  return model.Status in (GRB.OPTIMAL, GRB.SUBOPTIMAL)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--minimum-width", type=int, default=1)
  parser.add_argument("--maximum-width", type=int, default=6)
  parser.add_argument("--gurobi-candidates", type=int, default=8)
  parser.add_argument("--time-limit", type=float, default=120.0)
  parser.add_argument("--include-trade-anf", action="store_true")
  parser.add_argument("--include-gadget-witnesses", action="store_true")
  parser.add_argument("--require-trade-anf", action="store_true")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  maximum_candidates = (
    12 + (19 if args.include_gadget_witnesses else 0)
    + (1 if args.include_trade_anf else 0)
  )
  if args.require_trade_anf and not args.include_trade_anf:
    parser.error("--require-trade-anf requires --include-trade-anf")
  if not 1 <= args.minimum_width <= args.maximum_width <= maximum_candidates:
    parser.error(
      f"require 1 <= minimum-width <= maximum-width <= {maximum_candidates}"
    )

  candidates = _tower_columns(
    args.include_trade_anf,
    args.include_gadget_witnesses,
  )
  permutation = modinv_gf2_8_permutation()
  true_rows = tuple(
    _bits(value, 8) + _bits(permutation[value], 8)
    for value in range(256)
  )
  records = []
  survivors = []
  for width in range(args.minimum_width, args.maximum_width + 1):
    dimension = qubo_coefficient_count(16 + width)
    histogram: dict[int, int] = {}
    for selected in combinations(range(len(candidates)), width):
      if args.require_trade_anf and len(candidates) - 1 not in selected:
        continue
      rows: list[tuple[int, ...]] = []
      for input_value, semantic in enumerate(true_rows):
        semantic_index = (input_value << 8) | permutation[input_value]
        auxiliary = tuple(
          candidates[index][1][semantic_index] for index in selected
        )
        rows.append(qubo_features(semantic + auxiliary))
      nullity = dimension - _rank_gf2(rows)
      histogram[nullity] = histogram.get(nullity, 0) + 1
      if nullity:
        survivors.append((nullity, selected))
    record = {
      "width": width,
      "candidate_count": sum(histogram.values()),
      "gf2_nullity_histogram": dict(sorted(histogram.items())),
    }
    records.append(record)
    print(json.dumps(record), flush=True)

  survivors.sort(key=lambda item: (len(item[1]), item[0], item[1]))
  probe_survivors = []
  probe_records = []
  for width in range(args.minimum_width, args.maximum_width + 1):
    group = [item for item in survivors if len(item[1]) == width]
    passed = []
    for item in group:
      _, selected = item
      if _passes_false_fiber_probe(
          true_rows,
          tuple(candidates[index][1] for index in selected),
          permutation,
      ):
        passed.append(item)
    probe_survivors.extend(passed)
    probe_record = {
      "width": width,
      "tested": len(group),
      "false_fiber_probe_survivors": len(passed),
    }
    probe_records.append(probe_record)
    print(json.dumps(probe_record), flush=True)

  scheduled = []
  for width in range(args.minimum_width, args.maximum_width + 1):
    group = [item for item in probe_survivors if len(item[1]) == width]
    # Keep the Gurobi budget balanced across widths.  A failed narrow witness
    # must not prevent structurally richer subsets from being tested.
    scheduled.extend(group[:args.gurobi_candidates])
  attempts = []
  table = tuple(
    output == permutation[input_value]
    for input_value in range(256)
    for output in range(256)
  )
  for nullity, selected in scheduled:
    result = synthesize_fixed_witness_qubo(
      table,
      16,
      tuple(candidates[index][1] for index in selected),
      time_limit=args.time_limit,
      maximum_iterations=1000,
    )
    attempt = {
      "signals": [candidates[index][0] for index in selected],
      "nullity": nullity,
      "status": result.status,
      "iterations": result.iterations,
      "cuts": result.cuts,
      "elapsed": result.elapsed,
      "message": result.message,
      "coefficients": (
        list(result.coefficients) if result.coefficients is not None else None
      ),
    }
    attempts.append(attempt)
    print(json.dumps({
      key: attempt[key] for key in (
        "signals", "nullity", "status", "iterations", "cuts", "elapsed"
      )
    }), flush=True)
    if result.status == "sat":
      break

  payload = {
    "relation": "modinv_gf2_8",
    "candidate_family": (
      "tower internal nibbles plus quadratic trade ANF"
      if args.include_trade_anf else "tower internal nibbles"
    ),
    "rank_screen": records,
    "rank_note": (
      "GF(2) full rank rigorously implies rational full rank; positive "
      "GF(2) nullity is only a survivor condition, not rational nullity"
    ),
    "survivor_count": len(survivors),
    "false_fiber_probe": probe_records,
    "false_fiber_probe_survivor_count": len(probe_survivors),
    "attempts": attempts,
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered)
    print(args.output)


if __name__ == "__main__":
  main()
