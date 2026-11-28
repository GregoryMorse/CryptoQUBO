#!/usr/bin/env python3
"""Solve the complete one-state modular quotient exposure as one MIP."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import itertools
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import (
  FixedWitnessQubo,
  _energy_vector,
  _integer_coefficients,
  _lifted_bits,
  synthesize_fixed_witness_qubo,
  verify_fixed_witness_qubo,
)
from scripts.extract_modular_quotient_farkas import (
  _bounded_weights,
  _encode,
  _feature_matrix,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--time-limit", type=float, default=600.0)
  parser.add_argument("--mip-focus", type=int, default=1)
  parser.add_argument(
    "--seed", type=int, default=0,
    help="Gurobi random seed for reproducible free-state search portfolios",
  )
  parser.add_argument(
    "--objective",
    choices=("feasibility", "l1", "state-l1", "normalized-margin"),
    default="feasibility",
  )
  parser.add_argument(
    "--state-boundary-template",
    choices=("unrestricted", "arithmetic", "ray", "canonical-x", "canonical-y"),
    default="unrestricted",
    help=(
      "restrict Q(z,1)-Q(z,0) to b0+bx*x+by*y+bq*q; this tests a "
      "solver-independent integer-value chart template"
    ),
  )
  parser.add_argument(
    "--boundary-ratio", type=int, nargs=4,
    metavar=("B0", "BX", "BY", "BQ"),
    help=(
      "with --state-boundary-template ray, impose one predicted arithmetic "
      "direction scale*(B0 + BX*x + BY*y + BQ*q)"
    ),
  )
  parser.add_argument(
    "--base-chart-template",
    choices=(
      "unrestricted", "arithmetic-quadratic", "column-sum", "column-channels",
      "bit-difference",
    ),
    default="unrestricted",
    help="restrict A(z) to a quadratic polynomial in integer x, y, and q",
  )
  parser.add_argument(
    "--chart-channels", type=int, default=1,
    help=(
      "for column-channels, use this many displacement-polynomial "
      "coefficients per variable-family/column class"
    ),
  )
  parser.add_argument(
    "--operand-symmetry", choices=("none", "same-state"), default="none",
    help="enforce invariance under exchanging the two residue operands",
  )
  parser.add_argument("--state-start-source", type=Path)
  parser.add_argument(
    "--fix-state-source", type=Path,
    help=(
      "fix every valid-pair state label from an existing exact artifact; "
      "this turns template analysis into a continuous exposure-cone slice"
    ),
  )
  parser.add_argument(
    "--conflict-source", type=Path, action="append", default=[],
    help="resumable SAT/Farkas artifacts providing exact state nogoods",
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  import gurobipy as gp
  from gurobipy import GRB
  from scipy import sparse

  modulus = int(args.modulus)
  target = int(args.target) % modulus
  width = (modulus - 1).bit_length()
  quotient_weights = _bounded_weights(modulus - 2)
  quotient_width = len(quotient_weights)
  input_count = 2 * width
  auxiliary_count = quotient_width + 1
  variable_count = input_count + auxiliary_count
  semantic_rows = tuple(itertools.product((0, 1), repeat=input_count))

  def values(row):
    return (
      sum(bit << index for index, bit in enumerate(row[:width])),
      sum(bit << index for index, bit in enumerate(row[width:])),
    )

  predicate = np.asarray(tuple(
    left < modulus and right < modulus and left * right % modulus == target
    for row in semantic_rows for left, right in (values(row),)
  ), dtype=bool)
  care = np.asarray(tuple(
    left < modulus and right < modulus
    for row in semantic_rows for left, right in (values(row),)
  ), dtype=bool)
  true_rows = tuple(map(int, np.flatnonzero(predicate)))
  true_position = {row: index for index, row in enumerate(true_rows)}
  quotient_by_semantic = []
  quotient_columns = [[] for _ in quotient_weights]
  for row in semantic_rows:
    left, right = values(row)
    quotient = min(max(0, (left * right - target) // modulus), modulus - 2)
    encoded = _encode(quotient, quotient_weights)
    quotient_by_semantic.append(encoded)
    for column, bit in zip(quotient_columns, encoded):
      column.append(bit)

  bits = _lifted_bits(variable_count)
  features = _feature_matrix(bits)
  coefficient_count = features.shape[1]
  lower_rhs = np.repeat(care & ~predicate, 1 << auxiliary_count).astype(float)
  model = gp.Model("complete-modular-quotient-one-state")
  model.Params.OutputFlag = 1
  model.Params.Threads = int(args.threads)
  model.Params.TimeLimit = float(args.time_limit)
  model.Params.MIPFocus = int(args.mip_focus)
  model.Params.Seed = int(args.seed)
  model.Params.DualReductions = 0
  coefficients = model.addMVar(
    coefficient_count, lb=-GRB.INFINITY, name="q"
  )
  base_template = str(args.base_chart_template)

  def pair_index(first: int, second: int) -> int:
    position = 1 + variable_count
    for left_index in range(variable_count):
      for right_index in range(left_index + 1, variable_count):
        if (left_index, right_index) == (first, second):
          return position
        position += 1
    raise AssertionError("coupling index was not found")

  if base_template == "arithmetic-quadratic":
    # a0 + ax*x + ay*y + aq*q + axx*x^2 + ayy*y^2 + aqq*q^2
    #    + axy*x*y + axq*x*q + ayq*y*q
    base = model.addMVar(10, lb=-GRB.INFINITY, name="base")
    model.addConstr(coefficients[0] == base[0])
    group_weights = (
      tuple(1 << bit for bit in range(width)),
      tuple(1 << bit for bit in range(width)),
      quotient_weights,
    )
    starts = (0, width, 2 * width)
    linear_parameters = (1, 2, 3)
    square_parameters = (4, 5, 6)
    for group, weights_group in enumerate(group_weights):
      for offset, weight in enumerate(weights_group):
        variable = starts[group] + offset
        model.addConstr(
          coefficients[1 + variable]
          == base[linear_parameters[group]] * weight
          + base[square_parameters[group]] * weight * weight
        )
      for first_offset in range(len(weights_group)):
        for second_offset in range(first_offset + 1, len(weights_group)):
          first = starts[group] + first_offset
          second = starts[group] + second_offset
          model.addConstr(
            coefficients[pair_index(first, second)]
            == 2 * base[square_parameters[group]]
            * weights_group[first_offset] * weights_group[second_offset]
          )
    for first_group, second_group, parameter in (
        (0, 1, 7), (0, 2, 8), (1, 2, 9)
    ):
      for first_offset, first_weight in enumerate(group_weights[first_group]):
        for second_offset, second_weight in enumerate(
            group_weights[second_group]
        ):
          first = starts[first_group] + first_offset
          second = starts[second_group] + second_offset
          model.addConstr(
            coefficients[pair_index(first, second)]
            == base[parameter] * first_weight * second_weight
          )
  chart_channels = int(args.chart_channels)
  if chart_channels < 1:
    raise ValueError("chart channel count must be positive")
  if base_template in ("column-sum", "bit-difference"):
    group_sizes = (width, width, quotient_width)
    starts = (0, width, 2 * width)
    representatives = {}
    for first_group in range(3):
      for second_group in range(first_group, 3):
        for first_offset in range(group_sizes[first_group]):
          for second_offset in range(group_sizes[second_group]):
            first = starts[first_group] + first_offset
            second = starts[second_group] + second_offset
            if first >= second:
              continue
            coordinate = (
              first_offset + second_offset
              if base_template == "column-sum" else
              second_offset - first_offset
            )
            key = first_group, second_group, coordinate
            index = pair_index(first, second)
            if key in representatives:
              model.addConstr(coefficients[index] == coefficients[
                representatives[key]
              ])
            else:
              representatives[key] = index
  if base_template == "column-channels":
    group_sizes = (width, width, quotient_width)
    starts = (0, width, 2 * width)
    parameters = {}
    for first_group in range(3):
      for second_group in range(first_group, 3):
        for first_offset in range(group_sizes[first_group]):
          for second_offset in range(group_sizes[second_group]):
            first = starts[first_group] + first_offset
            second = starts[second_group] + second_offset
            if first >= second:
              continue
            column = first_offset + second_offset
            displacement = second_offset - first_offset
            key = first_group, second_group, column
            if key not in parameters:
              parameters[key] = model.addMVar(
                chart_channels, lb=-GRB.INFINITY,
                name=f"channel_{first_group}_{second_group}_{column}",
              )
            channel = parameters[key]
            model.addConstr(
              coefficients[pair_index(first, second)]
              == gp.quicksum(
                channel[degree] * displacement ** degree
                for degree in range(chart_channels)
              )
            )
  boundary_template = str(args.state_boundary_template)
  imposed_boundary_ratio = None
  free_arithmetic_boundary = None
  if boundary_template != "unrestricted" or base_template != "unrestricted":
    # Template membership is the research claim.  A loose numerical incumbent
    # that can only be exactified after dropping the template is not evidence
    # for it, so use the strict settings from the first MIP solve rather than
    # only during fixed-state recovery.
    model.Params.NumericFocus = 3
    model.Params.FeasibilityTol = 1e-9
    model.Params.OptimalityTol = 1e-9
  if boundary_template == "arithmetic":
    boundary = model.addMVar(4, lb=-GRB.INFINITY, name="boundary")
    free_arithmetic_boundary = boundary
    state_variable = variable_count - 1

    model.addConstr(coefficients[1 + state_variable] == boundary[0])
    base_weights = (
      tuple(1 << bit for bit in range(width))
      + tuple(1 << bit for bit in range(width))
      + quotient_weights
    )
    families = (
      (1,) * width + (2,) * width + (3,) * quotient_width
    )
    for variable, (weight, family) in enumerate(zip(base_weights, families)):
      model.addConstr(
        coefficients[pair_index(variable, state_variable)]
        == weight * boundary[family]
      )
  if boundary_template == "ray":
    if args.boundary_ratio is None or not any(args.boundary_ratio):
      raise ValueError("ray boundary requires a nonzero --boundary-ratio")
    ratio = tuple(map(int, args.boundary_ratio))
    imposed_boundary_ratio = ratio
    scale = model.addVar(lb=-GRB.INFINITY, name="boundary_scale")
    state_variable = variable_count - 1
    model.addConstr(coefficients[1 + state_variable] == ratio[0] * scale)
    base_weights = (
      tuple(1 << bit for bit in range(width))
      + tuple(1 << bit for bit in range(width))
      + quotient_weights
    )
    families = (0,) * width + (1,) * width + (2,) * quotient_width
    for variable, (weight, family) in enumerate(zip(base_weights, families)):
      model.addConstr(
        coefficients[pair_index(variable, state_variable)]
        == weight * ratio[family + 1] * scale
      )
  if boundary_template in ("canonical-x", "canonical-y"):
    scale = model.addVar(lb=-GRB.INFINITY, name="boundary_scale")
    state_variable = variable_count - 1
    model.addConstr(
      coefficients[1 + state_variable] == (2 * modulus - 1) * scale
    )
    selected_family = 0 if boundary_template == "canonical-x" else 1
    imposed_boundary_ratio = (
      (2 * modulus - 1, -2, 0, -1)
      if selected_family == 0 else (2 * modulus - 1, 0, -2, -1)
    )
    for variable in range(state_variable):
      if variable < width:
        family = 0
        weight = 1 << variable
      elif variable < 2 * width:
        family = 1
        weight = 1 << (variable - width)
      else:
        family = 2
        weight = quotient_weights[variable - 2 * width]
      multiplier = -2 if family == selected_family else -1 if family == 2 else 0
      model.addConstr(
        coefficients[pair_index(variable, state_variable)]
        == multiplier * weight * scale
      )
  operand_symmetry = str(args.operand_symmetry)
  if operand_symmetry == "same-state":
    state_variable = variable_count - 1

    def swap_operand(variable: int) -> int:
      if variable < width:
        return variable + width
      if variable < 2 * width:
        return variable - width
      return variable

    for variable in range(state_variable):
      swapped = swap_operand(variable)
      model.addConstr(
        coefficients[1 + variable] == coefficients[1 + swapped]
      )
      model.addConstr(
        coefficients[pair_index(variable, state_variable)]
        == coefficients[pair_index(swapped, state_variable)]
      )
    for first in range(state_variable):
      for second in range(first + 1, state_variable):
        swapped = tuple(sorted((
          swap_operand(first), swap_operand(second)
        )))
        model.addConstr(
          coefficients[pair_index(first, second)]
          == coefficients[pair_index(*swapped)]
        )
  states = model.addMVar(len(true_rows), vtype=GRB.BINARY, name="state")
  if free_arithmetic_boundary is not None:
    for position, row in enumerate(true_rows):
      left, right = values(semantic_rows[row])
      quotient = (left * right - target) // modulus
      difference = (
        free_arithmetic_boundary[0]
        + left * free_arithmetic_boundary[1]
        + right * free_arithmetic_boundary[2]
        + quotient * free_arithmetic_boundary[3]
      )
      model.addGenConstrIndicator(
        states[position], False, difference >= 0,
        name=f"boundary_sign_zero_{position}",
      )
      model.addGenConstrIndicator(
        states[position], True, difference <= 0,
        name=f"boundary_sign_one_{position}",
      )
  ray_fixed_states = 0
  if imposed_boundary_ratio is not None:
    raw_boundary = []
    for row in true_rows:
      left, right = values(semantic_rows[row])
      quotient = (left * right - target) // modulus
      raw_boundary.append(
        imposed_boundary_ratio[0]
        + imposed_boundary_ratio[1] * left
        + imposed_boundary_ratio[2] * right
        + imposed_boundary_ratio[3] * quotient
      )
    first_nonzero = next((value for value in raw_boundary if value), None)
    if first_nonzero is not None:
      orientation = 1 if first_nonzero > 0 else -1
      for variable, value in zip(states.tolist(), raw_boundary):
        # Q(z,1)-Q(z,0) has this oriented sign.  A positive difference
        # selects chart zero; a negative difference selects chart one.
        state = 0 if orientation * value >= 0 else 1
        variable.LB = state
        variable.UB = state
        ray_fixed_states += 1
  objective_kind = str(args.objective)
  gamma = None
  absolute = None
  if objective_kind == "normalized-margin":
    gamma = model.addVar(lb=0.0, ub=1.0, name="gamma")
    joint = gp.MVar.fromlist([*coefficients.tolist(), gamma])
    augmented = sparse.hstack((
      sparse.csr_matrix(features.astype(np.float64)),
      sparse.csr_matrix(-lower_rhs.reshape(-1, 1)),
    ), format="csr")
    model.addMConstr(
      augmented, joint, GRB.GREATER_EQUAL,
      np.zeros(features.shape[0], dtype=float), name="lower",
    )
  else:
    model.addMConstr(
      sparse.csr_matrix(features.astype(np.float64)),
      coefficients, GRB.GREATER_EQUAL, lower_rhs, name="lower",
    )
  witness_rows = []
  for position, semantic in enumerate(true_rows):
    quotient_index = 0
    for bit in quotient_by_semantic[semantic]:
      quotient_index = (quotient_index << 1) | bit
    base = (semantic << auxiliary_count) | (quotient_index << 1)
    row_zero = base
    row_one = base | 1
    witness_rows.append((row_zero, row_one))
    expression_zero = features[row_zero].astype(float) @ coefficients
    expression_one = features[row_one].astype(float) @ coefficients
    model.addGenConstrIndicator(
      states[position], False, expression_zero == 0,
      name=f"select_zero_{semantic}",
    )
    model.addGenConstrIndicator(
      states[position], True, expression_one == 0,
      name=f"select_one_{semantic}",
    )
  model.addConstr(states[0] == 0, name="complement_symmetry")
  learned_nogoods = 0
  for source_path in args.conflict_source:
    source = json.loads(source_path.read_text(encoding="utf-8"))
    if int(source["modulus"]) != modulus:
      raise ValueError(f"conflict source {source_path} has wrong modulus")
    for conflict in source.get("refinement_conflict_details", ()):
      choices = tuple(
        (int(row), int(bit)) for row, bit in conflict["choices"]
      )
      if any(row not in true_position for row, _bit in choices):
        raise ValueError("conflict contains a non-valid semantic row")
      mismatches = gp.quicksum(
        1 - states[true_position[row]] if bit
        else states[true_position[row]]
        for row, bit in choices
      )
      model.addConstr(mismatches >= 1, name=f"nogood_{learned_nogoods}")
      learned_nogoods += 1
  def load_state_source(path: Path) -> dict[tuple[int, int], int]:
    source = json.loads(path.read_text(encoding="utf-8"))
    if int(source["modulus"]) != modulus:
      raise ValueError(f"state source {path} has wrong modulus")
    if "satisfying_state" in source:
      return {
        (int(item["x"]), int(item["y"])): int(item["state"])
        for item in source["satisfying_state"]
      }
    rows = source.get("color_witnesses", source.get("state_witnesses"))
    if rows is None:
      raise ValueError(f"state source {path} contains no state witnesses")
    return {
      (int(left), int(right)): int(state)
      for left, right, state in rows
    }

  if args.state_start_source is not None:
    start = load_state_source(args.state_start_source)
    states.Start = np.asarray([
      start.get(values(semantic_rows[row]), 0) for row in true_rows
    ], dtype=float)
  if args.fix_state_source is not None:
    fixed_states = load_state_source(args.fix_state_source)
    missing = [
      values(semantic_rows[row]) for row in true_rows
      if values(semantic_rows[row]) not in fixed_states
    ]
    if missing:
      raise ValueError(
        f"fixed state source omits {len(missing)} valid residue pairs"
      )
    for variable, row in zip(states.tolist(), true_rows):
      value = fixed_states[values(semantic_rows[row])]
      variable.LB = value
      variable.UB = value
  if objective_kind in ("l1", "state-l1", "normalized-margin"):
    absolute = model.addMVar(coefficient_count, lb=0.0, name="abs_q")
    model.addConstr(absolute >= coefficients)
    model.addConstr(absolute >= -coefficients)
    if objective_kind == "normalized-margin":
      model.addConstr(absolute.sum() <= 1.0, name="l1_normalization")
      model.setObjective(gamma, GRB.MAXIMIZE)
    elif objective_kind == "state-l1":
      state_variable = variable_count - 1
      state_indices = [1 + state_variable]
      state_indices.extend(
        pair_index(variable, state_variable)
        for variable in range(state_variable)
      )
      model.setObjective(
        gp.quicksum(absolute[index] for index in state_indices), GRB.MINIMIZE
      )
    else:
      model.setObjective(absolute.sum(), GRB.MINIMIZE)
  else:
    model.setObjective(0.0)
  started = perf_counter()
  model.optimize()
  elapsed = perf_counter() - started
  status_name = {
    GRB.OPTIMAL: "unknown",
    GRB.INFEASIBLE: "infeasible",
    GRB.TIME_LIMIT: "unknown",
    GRB.INTERRUPTED: "unknown",
  }.get(model.Status, "unknown")
  state_column = [0] * (1 << input_count)
  exact = None
  exact_recovery = None
  verification = None
  achieved_margin = (
    None if gamma is None or not model.SolCount else float(gamma.X)
  )
  positive_margin_candidate = (
    model.SolCount and (
      objective_kind != "normalized-margin"
      or achieved_margin is not None and achieved_margin > 1e-9
    )
  )
  if positive_margin_candidate:
    selected = tuple(int(value > 0.5) for value in states.X)
    for semantic, state in zip(true_rows, selected):
      state_column[semantic] = state
    try:
      integers = _integer_coefficients(coefficients.tolist(), 1_000_000)
      provisional = FixedWitnessQubo(
        "sat", input_count, auxiliary_count, integers,
        tuple(map(tuple, quotient_columns)) + (tuple(state_column),),
        1, features.shape[0], elapsed, "complete MIP candidate",
      )
      valid, verification = verify_fixed_witness_qubo(
        predicate, provisional, care_mask=care
      )
      if valid:
        exact = provisional
        exact_recovery = "direct-rational-reconstruction"
        status_name = "sat"
    except (ValueError, OverflowError) as error:
      verification = str(error)
    if exact is None:
      # Preserve every structural template while removing the binary search.
      # A numerically feasible MIP point can sit too close to an active face
      # for independent coefficient rounding.  Fixing the selected labels
      # turns the same model into a continuous rational LP; reconstruct only
      # after resolving that LP at tighter tolerances.
      for variable, value in zip(states.tolist(), selected):
        variable.LB = value
        variable.UB = value
      model.Params.NumericFocus = 3
      model.Params.FeasibilityTol = 1e-9
      model.Params.OptimalityTol = 1e-9
      remaining = max(1.0, float(args.time_limit) - elapsed)
      model.Params.TimeLimit = remaining
      model.setObjective(0.0)
      model.optimize()
      if model.SolCount:
        try:
          integers = _integer_coefficients(
            coefficients.tolist(), 100_000_000
          )
          structured = FixedWitnessQubo(
            "sat", input_count, auxiliary_count, integers,
            tuple(map(tuple, quotient_columns)) + (tuple(state_column),),
            1, features.shape[0], perf_counter() - started,
            "template-preserving fixed-state reconstruction",
          )
          valid, verification = verify_fixed_witness_qubo(
            predicate, structured, care_mask=care
          )
          if valid:
            exact = structured
            exact_recovery = "template-fixed-state-rational-reconstruction"
            status_name = "sat"
        except (ValueError, OverflowError) as error:
          verification = str(error)
    if exact is None:
      remaining = max(1.0, float(args.time_limit) - elapsed)
      recovered = synthesize_fixed_witness_qubo(
        predicate,
        input_count,
        tuple(quotient_columns) + (tuple(state_column),),
        time_limit=remaining,
        eager_constraints=True,
        care_mask=care,
        threads=int(args.threads),
      )
      if recovered.status == "sat":
        exact = recovered
        exact_recovery = "unrestricted-fixed-witness-fallback"
        status_name = "sat"
        verification = recovered.message
  payload = {
    "format": "cryptoqubo.modular-quotient-one-state-mip.v1",
    "modulus": modulus,
    "target": target,
    "residue_bits": width,
    "quotient_weights": quotient_weights,
    "mip_status": int(model.Status),
    "status": status_name,
    "objective": objective_kind,
    "solver_seed": int(args.seed),
    "state_boundary_template": boundary_template,
    "boundary_ratio": (
      None if args.boundary_ratio is None
      else tuple(map(int, args.boundary_ratio))
    ),
    "ray_fixed_states": ray_fixed_states,
    "base_chart_template": base_template,
    "chart_channels": chart_channels,
    "operand_symmetry": operand_symmetry,
    "exact_recovery": exact_recovery,
    "achieved_margin": achieved_margin,
    "objective_bound": (
      None if not hasattr(model, "ObjBound") else float(model.ObjBound)
    ),
    "solution_count": int(model.SolCount),
    "node_count": float(model.NodeCount),
    "learned_nogoods": learned_nogoods,
    "fixed_state_source": (
      None if args.fix_state_source is None
      else args.fix_state_source.as_posix()
    ),
    "runtime": elapsed,
    "state_witnesses": tuple(
      (*values(semantic_rows[row]), state_column[row]) for row in true_rows
    ) if positive_margin_candidate else (),
    "verification": verification,
    "result": None if exact is None else {
      key: value for key, value in asdict(exact).items()
      if key != "auxiliary_truth_columns"
    },
  }
  model.dispose()
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(json.dumps({
    "modulus": modulus,
    "status": status_name,
    "mip_status": payload["mip_status"],
    "solutions": payload["solution_count"],
    "nodes": payload["node_count"],
    "runtime": elapsed,
    "verification": verification,
  }))


if __name__ == "__main__":
  main()
