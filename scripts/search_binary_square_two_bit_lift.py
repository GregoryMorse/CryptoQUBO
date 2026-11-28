#!/usr/bin/env python3
"""Jointly search two new square-codebook bits above a fixed low-bit scaffold."""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
from math import gcd, lcm
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import qubo_coefficient_count
from compiler.global_exposure_qubo import (
  FixedWitnessQubo,
  synthesize_fixed_witness_qubo,
  verify_fixed_witness_qubo,
)
from compiler.trade_qubo import octahedral_trade_hyperedges
from sat_qubo.binary_square import (
  KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS,
  binary_square_auxiliary_columns,
  binary_square_relation_table,
)


def _primitive(values, maximum_denominator: int) -> tuple[int, ...]:
  rationals = [
    Fraction(float(value)).limit_denominator(maximum_denominator)
    for value in values
  ]
  denominator = 1
  for value in rationals:
    denominator = lcm(denominator, value.denominator)
  integers = [
    value.numerator * (denominator // value.denominator)
    for value in rationals
  ]
  divisor = 0
  for value in integers:
    divisor = gcd(divisor, abs(value))
  if not divisor:
    raise ValueError("the zero polynomial is not an exposure")
  return tuple(value // divisor for value in integers)


def _assemble(
  base: np.ndarray,
  first: np.ndarray,
  second: np.ndarray,
  cross: float,
  base_variables: int,
) -> tuple[float, ...]:
  """Convert four-layer coefficients to ordinary QUBO feature order."""

  total_variables = base_variables + 2
  result = np.zeros(qubo_coefficient_count(total_variables), dtype=float)
  result[0] = base[0]
  result[1:1 + base_variables] = base[1:1 + base_variables]
  result[1 + base_variables] = first[0]
  result[2 + base_variables] = second[0]

  base_pair = 1 + base_variables
  output_pair = 1 + total_variables
  for left in range(total_variables):
    for right in range(left + 1, total_variables):
      if right < base_variables:
        result[output_pair] = base[base_pair]
        base_pair += 1
      elif left < base_variables and right == base_variables:
        result[output_pair] = first[1 + left]
      elif left < base_variables:
        result[output_pair] = second[1 + left]
      else:
        result[output_pair] = cross
      output_pair += 1
  return tuple(map(float, result))


def _four_layer_energies(base, first, second, cross):
  """Return energies in auxiliary-label order 00, 01, 10, 11."""

  return (
    base,
    base + second,
    base + first,
    base + first + second + cross,
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("width", type=int, default=6)
  parser.add_argument(
    "--scaffold-width",
    type=int,
    default=4,
    help="retain this known low-bit codebook and jointly replace later bits",
  )
  parser.add_argument("--time-limit", type=float, default=14_400)
  parser.add_argument("--threads", type=int, default=16)
  parser.add_argument("--initial-rows", type=int, default=4096)
  parser.add_argument("--separation-batch", type=int, default=4096)
  parser.add_argument(
    "--lazy-separation",
    action="store_true",
    help="separate global lower rows inside one persistent MIP tree",
  )
  parser.add_argument("--recovery-time-limit", type=float, default=1800)
  parser.add_argument("--maximum-denominator", type=int, default=1_000_000)
  parser.add_argument(
    "--coefficient-bound",
    type=float,
    help="symmetric floating discovery bound; bounded UNSAT is not global UNSAT",
  )
  parser.add_argument(
    "--seed-supports-json",
    type=Path,
    help="periodically lift the next two all_supports from this certificate",
  )
  parser.add_argument(
    "--minimum-seed-distance",
    type=int,
    default=0,
    help="minimum valid-x color labels differing from the periodic seed",
  )
  parser.add_argument(
    "--maximum-seed-distance",
    type=int,
    help="maximum valid-x color labels differing from the periodic seed",
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  if args.scaffold_width not in KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS:
    raise ValueError("the requested scaffold width has no known codebook")
  if not 1 <= args.scaffold_width < args.width:
    raise ValueError("scaffold width must be smaller than the target width")

  import gurobipy as gp
  from gurobipy import GRB

  started = perf_counter()
  table = binary_square_relation_table(args.width)
  input_count = 3 * args.width
  true_rows = tuple(index for index, value in enumerate(table) if value)
  source_supports = KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS[
    args.scaffold_width
  ]
  low_mask = (1 << args.scaffold_width) - 1
  lifted_supports = tuple(
    tuple(
      x for x in range(1 << args.width)
      if (x & low_mask) in frozenset(support)
    )
    for support in source_supports
  )
  scaffold = binary_square_auxiliary_columns(args.width, lifted_supports)
  scaffold_count = len(scaffold)
  base_variables = input_count + scaffold_count
  base_rows = 1 << base_variables
  raw = np.arange(base_rows, dtype=np.uint32)
  shifts = np.arange(base_variables - 1, -1, -1, dtype=np.uint32)
  bits = ((raw[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  base_features = np.empty(
    (base_rows, qubo_coefficient_count(base_variables)), dtype=np.int8
  )
  base_features[:, 0] = 1
  base_features[:, 1:1 + base_variables] = bits
  feature = 1 + base_variables
  for left in range(base_variables):
    for right in range(left + 1, base_variables):
      base_features[:, feature] = bits[:, left] * bits[:, right]
      feature += 1
  affine_features = np.column_stack((
    np.ones(base_rows, dtype=np.int8), bits
  ))
  semantic_indices = raw >> scaffold_count
  margins = np.logical_not(
    np.asarray(table, dtype=bool)[semantic_indices]
  ).astype(np.float64)

  selected_base_rows = []
  for original in true_rows:
    color = 0
    for column in scaffold:
      color = (color << 1) | int(column[original])
    selected_base_rows.append((original << scaffold_count) | color)
  selected_base_rows = np.asarray(selected_base_rows, dtype=np.int64)

  model = gp.Model("binary-square-two-bit-refinement")
  model.Params.OutputFlag = 0
  model.Params.Threads = args.threads
  model.Params.MIPFocus = 1
  model.Params.IntegralityFocus = 1
  coefficient_bound = (
    GRB.INFINITY
    if args.coefficient_bound is None else args.coefficient_bound
  )
  if coefficient_bound <= 0:
    raise ValueError("--coefficient-bound must be positive")
  base = model.addMVar(
    base_features.shape[1],
    lb=-coefficient_bound,
    ub=coefficient_bound,
    name="base",
  )
  first = model.addMVar(
    base_variables + 1,
    lb=-coefficient_bound,
    ub=coefficient_bound,
    name="first",
  )
  second = model.addMVar(
    base_variables + 1,
    lb=-coefficient_bound,
    ub=coefficient_bound,
    name="second",
  )
  cross = model.addVar(
    lb=-coefficient_bound, ub=coefficient_bound, name="cross"
  )
  colors = model.addMVar(
    (len(true_rows), 4), vtype=GRB.BINARY, name="color"
  )
  model.addConstr(colors.sum(axis=1) == 1)
  colors[0, 0].LB = 1
  trade_hyperedges = octahedral_trade_hyperedges(table, input_count)
  active_trade_hyperedges = tuple(
    edge for edge in trade_hyperedges
    if all(sum(column[row] for row in edge) % 2 == 0 for column in scaffold)
  )
  true_group = {row: group for group, row in enumerate(true_rows)}
  for trade_index, edge in enumerate(active_trade_hyperedges):
    parities = []
    for coordinate, labels in enumerate(((2, 3), (1, 3))):
      parity = model.addVar(
        vtype=GRB.BINARY,
        name=f"trade_parity_{trade_index}_{coordinate}",
      )
      half = model.addVar(
        lb=0,
        ub=2,
        vtype=GRB.INTEGER,
        name=f"trade_half_{trade_index}_{coordinate}",
      )
      model.addConstr(
        gp.quicksum(
          colors[true_group[row], label].item()
          for row in edge
          for label in labels
        ) == 2 * half + parity
      )
      parities.append(parity)
    model.addConstr(gp.quicksum(parities) >= 1)

  # Warm-start from the known width-five refinement, periodically lifted.
  start = np.zeros((len(true_rows), 4), dtype=float)
  seed_description = "all-zero"
  if args.seed_supports_json is not None:
    seed_payload = json.loads(
      args.seed_supports_json.read_text(encoding="utf-8")
    )
    seed_width = int(seed_payload.get(
      "target_width", seed_payload.get("width", args.width - 1)
    ))
    previous = tuple(
      tuple(map(int, support)) for support in seed_payload["all_supports"]
    )
    seed_description = str(args.seed_supports_json)
  elif args.width - 1 in KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS:
    seed_width = args.width - 1
    previous = KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS[seed_width]
    seed_description = f"known-width-{seed_width}"
  else:
    previous = ()
    seed_width = 0
  if previous:
    retained = len(source_supports)
    raw_new_supports = previous[retained:retained + 2]
    if args.seed_supports_json is not None and len(raw_new_supports) != 2:
      raise ValueError("the seed certificate has fewer than two new supports")
    new_supports = tuple(map(frozenset, raw_new_supports))
    new_supports += (frozenset(),) * (2 - len(new_supports))
    previous_mask = (1 << seed_width) - 1
    for group, original in enumerate(true_rows):
      x = original >> (2 * args.width)
      label = sum(
        int((x & previous_mask) in support) << (1 - coordinate)
        for coordinate, support in enumerate(new_supports)
      )
      start[group, label] = 1
  else:
    start[:, 0] = 1
  colors.Start = start
  if args.minimum_seed_distance or args.maximum_seed_distance is not None:
    if args.seed_supports_json is None:
      raise ValueError(
        "seed-distance bounds require --seed-supports-json"
      )
    maximum_distance = (
      len(true_rows)
      if args.maximum_seed_distance is None
      else args.maximum_seed_distance
    )
    if not 0 <= args.minimum_seed_distance <= maximum_distance <= len(true_rows):
      raise ValueError("--maximum-seed-distance is outside the valid range")
    seed_labels = np.argmax(start, axis=1)
    matches = gp.quicksum(
      colors[group, int(label)].item()
      for group, label in enumerate(seed_labels)
    )
    model.addConstr(matches >= len(true_rows) - maximum_distance)
    model.addConstr(
      matches <= len(true_rows) - args.minimum_seed_distance
    )
  model.setObjective(0)

  def layer(row: int, label: int):
    expression = base_features[row].astype(float) @ base
    if label & 2:
      expression += affine_features[row].astype(float) @ first
    if label & 1:
      expression += affine_features[row].astype(float) @ second
    if label == 3:
      expression += cross
    return expression

  for group, row in enumerate(selected_base_rows):
    for label in range(4):
      model.addGenConstrIndicator(
        colors[group, label].item(), True, layer(int(row), label),
        GRB.EQUAL, 0.0,
      )

  active: set[int] = set()

  def add_rows(rows) -> None:
    chosen = np.asarray([
      int(row) for row in rows if int(row) not in active
    ], dtype=np.int64)
    if not len(chosen):
      return
    base_energy = base_features[chosen].astype(float) @ base
    first_energy = affine_features[chosen].astype(float) @ first
    second_energy = affine_features[chosen].astype(float) @ second
    required = margins[chosen]
    model.addConstr(base_energy >= required)
    model.addConstr(base_energy + first_energy >= required)
    model.addConstr(base_energy + second_energy >= required)
    model.addConstr(
      base_energy + first_energy + second_energy + cross >= required
    )
    active.update(map(int, chosen))

  stride = max(1, base_rows // max(1, args.initial_rows))
  add_rows(range(0, base_rows, stride))
  add_rows(selected_base_rows)
  status = "unknown"
  message = "time limit reached"
  selected_colors: np.ndarray | None = None
  floating: tuple[float, ...] | None = None
  best_violation_count: int | None = None
  best_colors: np.ndarray | None = None
  iterations = 0
  if args.lazy_separation:
    model.Params.LazyConstraints = 1
    model.Params.TimeLimit = max(
      0.01, args.time_limit - (perf_counter() - started)
    )
    base_variables_list = [
      base[index].item() for index in range(base.shape[0])
    ]
    first_variables_list = [
      first[index].item() for index in range(first.shape[0])
    ]
    second_variables_list = [
      second[index].item() for index in range(second.shape[0])
    ]
    color_variables_list = [
      colors[group, label].item()
      for group in range(colors.shape[0])
      for label in range(colors.shape[1])
    ]
    lazy_pairs: set[tuple[int, int]] = set()
    callback_checks = 0

    def lazy_callback(callback_model, where) -> None:
      nonlocal callback_checks, best_violation_count, best_colors
      if where != GRB.Callback.MIPSOL:
        return
      callback_checks += 1
      base_value = np.asarray(
        callback_model.cbGetSolution(base_variables_list), dtype=float
      )
      first_value = np.asarray(
        callback_model.cbGetSolution(first_variables_list), dtype=float
      )
      second_value = np.asarray(
        callback_model.cbGetSolution(second_variables_list), dtype=float
      )
      cross_value = float(callback_model.cbGetSolution(cross))
      energies = _four_layer_energies(
        base_features @ base_value,
        affine_features @ first_value,
        affine_features @ second_value,
        cross_value,
      )
      violations = []
      for label, energy in enumerate(energies):
        for row in np.flatnonzero(margins - energy > 1e-7):
          pair = (int(row), label)
          if pair not in lazy_pairs:
            violations.append((
              float(margins[row] - energy[row]), int(row), label
            ))
      violations.sort(reverse=True)
      if (
        best_violation_count is None
        or len(violations) < best_violation_count
      ):
        best_violation_count = len(violations)
        color_values = np.asarray(
          callback_model.cbGetSolution(color_variables_list), dtype=float
        ).reshape(colors.shape)
        best_colors = np.argmax(color_values, axis=1)
      selected = violations[:args.separation_batch]
      for _deficit, row, label in selected:
        callback_model.cbLazy(layer(row, label) >= float(margins[row]))
        lazy_pairs.add((row, label))
      print(json.dumps({
        "event": "lazy-separation",
        "callback_check": callback_checks,
        "elapsed": perf_counter() - started,
        "lazy_constraints": len(lazy_pairs),
        "violations": len(violations),
        "added": len(selected),
      }), flush=True)

    model.optimize(lazy_callback)
    iterations = callback_checks
    active.update(row for row, _label in lazy_pairs)
    if model.SolCount:
      base_value = base.X.copy()
      first_value = first.X.copy()
      second_value = second.X.copy()
      cross_value = float(cross.X)
      layer_00 = base_features @ base_value
      layer_10 = layer_00 + affine_features @ first_value
      layer_01 = layer_00 + affine_features @ second_value
      layer_11 = layer_10 + affine_features @ second_value + cross_value
      worst = max(float(np.max(margins - energy)) for energy in (
        layer_00, layer_10, layer_01, layer_11
      ))
      if worst <= 1e-7:
        selected_colors = np.argmax(colors.X, axis=1)
        floating = _assemble(
          base_value, first_value, second_value, cross_value, base_variables
        )
        status = "floating-sat"
        message = "lazy branch-and-cut found a global four-layer exposure"
      else:
        message = f"lazy separation ended with residual deficit {worst}"
    elif model.Status == GRB.INFEASIBLE:
      if args.coefficient_bound is None:
        status = "scaffold-unsat"
        message = "lazy branch-and-cut excluded every four-color lift"
      else:
        status = "coefficient-bound-unsat"
        message = "lazy branch-and-cut excluded the coefficient bound"
    else:
      message = f"Gurobi stopped with status {model.Status}"
  else:
    while perf_counter() - started < args.time_limit:
      iterations += 1
      model.Params.TimeLimit = max(
        0.01, args.time_limit - (perf_counter() - started)
      )
      model.optimize()
      if model.SolCount == 0:
        if model.Status == GRB.INFEASIBLE:
          if args.coefficient_bound is None:
            status = "scaffold-unsat"
            message = (
              "the active exact row subset excludes every four-color lift"
            )
          else:
            status = "coefficient-bound-unsat"
            message = (
              "the active row subset excludes the requested coefficient bound"
            )
        else:
          message = f"Gurobi stopped with status {model.Status}"
        break
      base_value = base.X.copy()
      first_value = first.X.copy()
      second_value = second.X.copy()
      cross_value = float(cross.X)
      layer_00 = base_features @ base_value
      layer_10 = layer_00 + affine_features @ first_value
      layer_01 = layer_00 + affine_features @ second_value
      layer_11 = layer_10 + affine_features @ second_value + cross_value
      deficits = np.maximum.reduce((
        margins - layer_00,
        margins - layer_10,
        margins - layer_01,
        margins - layer_11,
      ))
      violating = np.asarray([
        row for row in np.flatnonzero(deficits > 1e-7)
        if int(row) not in active
      ], dtype=np.int64)
      print(json.dumps({
        "event": "separation",
        "iteration": iterations,
        "elapsed": perf_counter() - started,
        "active_rows": len(active),
        "violations": len(violating),
      }), flush=True)
      if not len(violating):
        selected_colors = np.argmax(colors.X, axis=1)
        floating = _assemble(
          base_value, first_value, second_value, cross_value, base_variables
        )
        status = "floating-sat"
        message = "global floating four-layer exposure found"
        break
      order = violating[np.argsort(deficits[violating])[
        -args.separation_batch:
      ]]
      add_rows(order)

  columns: tuple[tuple[int, ...], ...] = ()
  encoding: FixedWitnessQubo | None = None
  if floating is not None and selected_colors is not None:
    free_columns = []
    for coordinate in (1, 0):
      column = [0] * len(table)
      for original, color in zip(true_rows, selected_colors):
        column[original] = (int(color) >> coordinate) & 1
      free_columns.append(tuple(column))
    columns = scaffold + tuple(free_columns)
    try:
      integers = _primitive(floating, args.maximum_denominator)
      provisional = FixedWitnessQubo(
        "sat", input_count, len(columns), integers, columns,
        iterations, len(active), perf_counter() - started, "provisional",
      )
      valid, exact_message = verify_fixed_witness_qubo(table, provisional)
      if valid:
        encoding = provisional
        status = "sat"
        message = exact_message
    except ValueError:
      pass
    if encoding is None:
      encoding = synthesize_fixed_witness_qubo(
        table,
        input_count,
        columns,
        time_limit=args.recovery_time_limit,
        cut_batch_size=args.separation_batch,
      )
      if encoding.status == "sat":
        status = "sat"
        message = encoding.message
      else:
        status = "recovery-unknown"
        message = encoding.message

  free_supports = []
  if selected_colors is not None:
    for coordinate in (1, 0):
      free_supports.append([
        original >> (2 * args.width)
        for original, color in zip(true_rows, selected_colors)
        if (int(color) >> coordinate) & 1
      ])
  best_free_supports = []
  if best_colors is not None:
    for coordinate in (1, 0):
      best_free_supports.append([
        original >> (2 * args.width)
        for original, color in zip(true_rows, best_colors)
        if (int(color) >> coordinate) & 1
      ])
  payload: dict[str, object] = {
    "relation": "unsigned-binary-square",
    "target_width": args.width,
    "scaffold_width": args.scaffold_width,
    "construction": "low-bit-scaffold-plus-two-joint-free-coordinates",
    "seed": seed_description,
    "minimum_seed_distance": args.minimum_seed_distance,
    "maximum_seed_distance": args.maximum_seed_distance,
    "coefficient_bound": args.coefficient_bound,
    "trade_hyperedges": len(trade_hyperedges),
    "active_trade_hyperedges": len(active_trade_hyperedges),
    "lifted_supports": lifted_supports,
    "free_supports": free_supports,
    "best_violation_count": best_violation_count,
    "best_free_supports": best_free_supports,
    "status": status,
    "iterations": iterations,
    "active_rows": len(active),
    "seconds": perf_counter() - started,
    "message": message,
  }
  if encoding is not None and encoding.status == "sat":
    payload["coefficients"] = encoding.coefficients
    payload["all_supports"] = lifted_supports + tuple(
      tuple(support) for support in free_supports
    )
    payload["metrics"] = {
      "semantic_variables": input_count,
      "auxiliary_variables": len(columns),
      "total_variables": input_count + len(columns),
      "nonzero_coefficients": sum(
        coefficient != 0 for coefficient in encoding.coefficients or ()
      ),
      "maximum_absolute_coefficient": max(
        map(abs, encoding.coefficients or ()), default=0
      ),
    }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
    print(args.output)


if __name__ == "__main__":
  main()
