#!/usr/bin/env python3
"""Jointly search positional weights and a max-Q leaf by Logic-Benders.

The master chooses modular positional weights, all decoded residue labels, and
one zero representative for every unit inverse fiber.  A theory oracle chooses
only the bounded QUBO coefficients.  An IIS containing invalid-row gaps and
representative-zero equalities yields the sound mixed cut

  some IIS-invalid row becomes valid, or some IIS representative changes.

For a fixed transducer grammar this avoids enumerating radix tuples while
remaining exact.  The ordinary additive radix is the one-state grammar
``transitions=(0,0), emissions=(0,1)``.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path
import sys
import time
from typing import Sequence

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_p23_compact_maxq2_radices import make_features
from scripts.search_weighted_transducer_leaf import (
  relation_from_tables,
  verify_shared_leaf,
)


def parse_int_tuple(text: str) -> tuple[int, ...]:
  try:
    values = tuple(map(int, text.split(",")))
  except ValueError as error:
    raise argparse.ArgumentTypeError(str(error)) from error
  if not values:
    raise argparse.ArgumentTypeError("expected a nonempty comma-separated tuple")
  return values


def unit_residues(modulus: int) -> tuple[int, ...]:
  return tuple(value for value in range(1, modulus) if math.gcd(value, modulus) == 1)


def emission_vectors(
    width: int,
    transitions: Sequence[int],
    emissions: Sequence[int],
    terminal_emissions: Sequence[int] | None = None,
) -> tuple[tuple[int, ...], ...]:
  """Return each word's state-dependent coefficient on every position weight."""
  states = len(transitions) // 2
  if len(transitions) != 2 * states or len(emissions) != 2 * states:
    raise ValueError("transition and emission tables must have equal even length")
  if any(target < 0 or target >= states for target in transitions):
    raise ValueError("transition target is outside the state set")
  if terminal_emissions is not None and len(terminal_emissions) != states:
    raise ValueError("terminal-emission table must contain one value per state")
  result = []
  for word in range(1 << width):
    state = 0
    vector = []
    for bit_index in range(width):
      bit = (word >> bit_index) & 1
      vector.append(int(emissions[2 * state + bit]))
      state = int(transitions[2 * state + bit])
    if terminal_emissions is not None:
      vector.append(int(terminal_emissions[state]))
    result.append(tuple(vector))
  return tuple(result)


def decoded_table(
    modulus: int,
    vectors: Sequence[Sequence[int]],
    weights: Sequence[int],
) -> tuple[int, ...]:
  return tuple(
    sum(coefficient * weight for coefficient, weight in zip(vector, weights))
    % modulus
    for vector in vectors
  )


@dataclass(frozen=True)
class TheoryResult:
  status: str
  coefficients: tuple[int, ...]
  invalid_core: tuple[int, ...]
  representative_core: tuple[int, ...]
  seconds: float


def theory_oracle(
    env,
    features: np.ndarray,
    invalid_rows: Sequence[int],
    representatives: Sequence[int],
    *,
    bound: int,
    integer: bool,
    timeout: float,
) -> TheoryResult:
  """Solve a coefficient theory and shrink the optional part of an IIS."""
  import gurobipy as gp
  from gurobipy import GRB

  started = time.monotonic()
  model = gp.Model(env=env)
  model.Params.OutputFlag = 0
  model.Params.Threads = 1
  model.Params.Presolve = 2
  model.Params.NumericFocus = 3
  model.Params.DualReductions = 0
  model.Params.InfUnbdInfo = 1
  model.Params.TimeLimit = timeout
  q = model.addMVar(
    features.shape[1], lb=-bound, ub=bound,
    vtype=GRB.INTEGER if integer else GRB.CONTINUOUS, name="q",
  )
  # Global nonnegativity is permanent and makes the leaf composable with a
  # separately enforced automaton legality penalty.
  model.addMConstr(
    features, q, GRB.GREATER_EQUAL,
    np.zeros(len(features), dtype=np.float64), name="global_nonnegative",
  )
  invalid_handles = {
    int(row): model.addConstr(
      gp.quicksum(
        float(value) * q[column].item()
        for column, value in enumerate(features[int(row)]) if value
      ) >= 1.0,
      name=f"invalid_{int(row)}",
    )
    for row in sorted(set(map(int, invalid_rows)))
  }
  representative_handles = {
    int(row): model.addConstr(
      gp.quicksum(
        float(value) * q[column].item()
        for column, value in enumerate(features[int(row)]) if value
      ) == 0.0,
      name=f"zero_{int(row)}",
    )
    for row in sorted(set(map(int, representatives)))
  }
  model.setObjective(0.0, GRB.MINIMIZE)
  try:
    model.optimize()
    if model.SolCount:
      raw = tuple(float(value) for value in q.X)
      if integer:
        coefficients = tuple(int(round(value)) for value in raw)
      else:
        coefficients = ()
      return TheoryResult(
        "feasible", coefficients, (), (), time.monotonic() - started
      )
    if model.Status == GRB.TIME_LIMIT:
      return TheoryResult("timeout", (), (), (), time.monotonic() - started)
    if model.Status != GRB.INFEASIBLE:
      return TheoryResult(
        f"gurobi_{model.Status}", (), (), (), time.monotonic() - started
      )

    model.computeIIS()
    active_invalid = {
      row for row, handle in invalid_handles.items() if handle.IISConstr
    }
    active_representatives = {
      row for row, handle in representative_handles.items() if handle.IISConstr
    }
    # Relax everything outside the projected optional core.
    for row, handle in invalid_handles.items():
      if row not in active_invalid:
        handle.RHS = 0.0
    for row, handle in representative_handles.items():
      if row not in active_representatives:
        handle.Sense = GRB.GREATER_EQUAL
        handle.RHS = 0.0
    model.update()
    model.optimize()
    if model.Status != GRB.INFEASIBLE:
      raise RuntimeError("mixed IIS projection did not remain infeasible")

    # Greedily shrink both kinds of optional conditions.  Unknown never
    # permits removing a condition from a proved cut.
    optional = [
      ("invalid", row) for row in sorted(active_invalid)
    ] + [
      ("representative", row) for row in sorted(active_representatives)
    ]
    for kind, row in optional:
      handle = (
        invalid_handles[row] if kind == "invalid"
        else representative_handles[row]
      )
      old_sense, old_rhs = handle.Sense, handle.RHS
      handle.Sense = GRB.GREATER_EQUAL
      handle.RHS = 0.0
      model.update()
      model.optimize()
      if model.Status == GRB.INFEASIBLE:
        if kind == "invalid":
          active_invalid.remove(row)
        else:
          active_representatives.remove(row)
      else:
        handle.Sense, handle.RHS = old_sense, old_rhs
        model.update()
    return TheoryResult(
      "infeasible", (), tuple(sorted(active_invalid)),
      tuple(sorted(active_representatives)), time.monotonic() - started,
    )
  finally:
    model.dispose()


def atomic_json(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def solve(args) -> dict:
  import gurobipy as gp
  from gurobipy import GRB

  left_vectors = emission_vectors(
    args.left_width, args.left_transitions, args.left_emissions,
    args.left_terminal_emissions,
  )
  right_vectors = emission_vectors(
    args.right_width, args.right_transitions, args.right_emissions,
    args.right_terminal_emissions,
  )
  units = unit_residues(args.modulus)
  _, features = make_features(args.left_width + args.right_width)
  left_count, right_count = len(left_vectors), len(right_vectors)

  env = gp.Env(empty=True)
  env.setParam("OutputFlag", 0)
  env.start()
  master = gp.Model(env=env)
  master.Params.OutputFlag = int(args.verbose)
  master.Params.Threads = args.master_threads
  master.Params.Presolve = 2
  master.Params.MIPFocus = 1
  master.Params.Seed = args.seed
  master.Params.TimeLimit = args.master_timeout
  # The master is a feasibility generator.  Proving its arbitrary diversity
  # objective optimal at every Benders iteration is wasted work.
  master.Params.SolutionLimit = 1

  left_parameter_count = len(left_vectors[0])
  right_parameter_count = len(right_vectors[0])
  left_weights = master.addVars(
    left_parameter_count, lb=1, ub=args.modulus - 1,
    vtype=GRB.INTEGER, name="left_weight",
  )
  right_weights = master.addVars(
    right_parameter_count, lb=1, ub=args.modulus - 1,
    vtype=GRB.INTEGER, name="right_weight",
  )
  # Paired unit scaling is a true symmetry for every fixed emission grammar.
  master.addConstr(left_weights[0] == 1, name="unit_scale_normalization")
  if len(args.left_transitions) == 2 and args.left_terminal_emissions is None:
    for bit in range(args.left_width - 1):
      master.addConstr(left_weights[bit] <= left_weights[bit + 1])
  if len(args.right_transitions) == 2 and args.right_terminal_emissions is None:
    for bit in range(args.right_width - 1):
      master.addConstr(right_weights[bit] <= right_weights[bit + 1])
  if args.fix_left_weights is not None:
    if len(args.fix_left_weights) != left_parameter_count:
      raise ValueError("fixed left-weight count does not match left width")
    for bit, value in enumerate(args.fix_left_weights):
      master.addConstr(left_weights[bit] == value)
  if args.fix_right_weights is not None:
    if len(args.fix_right_weights) != right_parameter_count:
      raise ValueError("fixed right-weight count does not match right width")
    for bit, value in enumerate(args.fix_right_weights):
      master.addConstr(right_weights[bit] == value)

  left_decode = master.addVars(
    left_count, args.modulus, vtype=GRB.BINARY, name="left_decode"
  )
  right_decode = master.addVars(
    right_count, args.modulus, vtype=GRB.BINARY, name="right_decode"
  )
  left_carry_bound = (
    args.left_width * max(map(abs, args.left_emissions), default=1)
    + max(map(abs, args.left_terminal_emissions or ()), default=0)
  )
  right_carry_bound = (
    args.right_width * max(map(abs, args.right_emissions), default=1)
    + max(map(abs, args.right_terminal_emissions or ()), default=0)
  )
  left_carry = master.addVars(
    left_count, lb=-left_carry_bound, ub=left_carry_bound,
    vtype=GRB.INTEGER, name="left_carry",
  )
  right_carry = master.addVars(
    right_count, lb=-right_carry_bound, ub=right_carry_bound,
    vtype=GRB.INTEGER, name="right_carry",
  )
  for word, vector in enumerate(left_vectors):
    master.addConstr(
      gp.quicksum(left_decode[word, residue] for residue in range(args.modulus))
      == 1
    )
    master.addConstr(
      gp.quicksum(vector[bit] * left_weights[bit]
                  for bit in range(left_parameter_count))
      == gp.quicksum(residue * left_decode[word, residue]
                     for residue in range(args.modulus))
      + args.modulus * left_carry[word]
    )
  for word, vector in enumerate(right_vectors):
    master.addConstr(
      gp.quicksum(right_decode[word, residue] for residue in range(args.modulus))
      == 1
    )
    master.addConstr(
      gp.quicksum(vector[bit] * right_weights[bit]
                  for bit in range(right_parameter_count))
      == gp.quicksum(residue * right_decode[word, residue]
                     for residue in range(args.modulus))
      + args.modulus * right_carry[word]
    )

  matched = master.addVars(
    left_count, right_count, vtype=GRB.BINARY, name="matched"
  )
  for left_word in range(left_count):
    left_unit = gp.quicksum(left_decode[left_word, unit] for unit in units)
    for right_word in range(right_count):
      value = matched[left_word, right_word]
      master.addConstr(value <= left_unit)
      for unit in units:
        left_label = left_decode[left_word, unit]
        right_label = right_decode[
          right_word, pow(unit, -1, args.modulus)
        ]
        master.addConstr(value >= left_label + right_label - 1)
        master.addConstr(value <= 1 - left_label + right_label)

  # One explicit representative per semantic fiber.  These variables are in
  # the search model only; the emitted leaf has no auxiliaries.
  left_select = master.addVars(
    len(units), left_count, vtype=GRB.BINARY, name="left_representative",
  )
  right_select = master.addVars(
    len(units), right_count, vtype=GRB.BINARY, name="right_representative",
  )
  for unit_index, unit in enumerate(units):
    inverse = pow(unit, -1, args.modulus)
    master.addConstr(
      gp.quicksum(left_select[unit_index, left_word]
                  for left_word in range(left_count)) == 1
    )
    master.addConstr(
      gp.quicksum(right_select[unit_index, right_word]
                  for right_word in range(right_count)) == 1
    )
    for left_word in range(left_count):
      master.addConstr(
        left_select[unit_index, left_word] <= left_decode[left_word, unit]
      )
    for right_word in range(right_count):
      master.addConstr(
        right_select[unit_index, right_word] <= right_decode[right_word, inverse]
      )

  # A deterministic but non-flat objective diversifies both weights and the
  # selected transversal after each learned cut.
  master.setObjective(
    gp.quicksum((bit + 1) * left_weights[bit]
                for bit in range(left_parameter_count))
    + gp.quicksum((bit + 7) * right_weights[bit]
                  for bit in range(right_parameter_count))
    + gp.quicksum(
      ((left_word + 101 * unit_index) & 0xff)
      * left_select[unit_index, left_word]
      for unit_index in range(len(units))
      for left_word in range(left_count)
    )
    + gp.quicksum(
      ((37 * right_word + 101 * unit_index) & 0xff)
      * right_select[unit_index, right_word]
      for unit_index in range(len(units))
      for right_word in range(right_count)
    ),
    GRB.MINIMIZE,
  )

  started = time.monotonic()
  records = []
  status = "unknown"
  coefficients: tuple[int, ...] = ()
  left = right = ()
  left_table = right_table = ()
  try:
    for iteration in range(1, args.max_iterations + 1):
      elapsed = time.monotonic() - started
      if elapsed >= args.wall_time:
        status = "wall_time"
        break
      master.Params.TimeLimit = min(args.master_timeout, args.wall_time - elapsed)
      master.optimize()
      if master.Status == GRB.INFEASIBLE:
        status = "unsat"
        break
      if not master.SolCount:
        status = "master_timeout"
        break

      left = tuple(int(round(left_weights[bit].X))
                   for bit in range(left_parameter_count))
      right = tuple(int(round(right_weights[bit].X))
                    for bit in range(right_parameter_count))
      left_table = decoded_table(args.modulus, left_vectors, left)
      right_table = decoded_table(args.modulus, right_vectors, right)
      relation = relation_from_tables(args.modulus, left_table, right_table)
      if relation is None:
        raise RuntimeError("master emitted a decoder without unit coverage")
      invalid_rows, groups = relation
      representatives = []
      representative_variables = {}
      for unit_index in range(len(units)):
        left_word = next(
          word for word in range(left_count)
          if left_select[unit_index, word].X > 0.5
        )
        right_word = next(
          word for word in range(right_count)
          if right_select[unit_index, word].X > 0.5
        )
        row = left_word | (right_word << args.left_width)
        representatives.append(row)
        representative_variables[row] = (
          left_select[unit_index, left_word],
          right_select[unit_index, right_word],
        )

      theory = theory_oracle(
        env, features, invalid_rows, representatives,
        bound=args.coefficient_bound, integer=False,
        timeout=args.theory_timeout,
      )
      domain = "continuous"
      if theory.status == "feasible":
        theory = theory_oracle(
          env, features, invalid_rows, representatives,
          bound=args.coefficient_bound, integer=True,
          timeout=args.theory_timeout,
        )
        domain = "integer"
      if theory.status == "feasible":
        coefficients = theory.coefficients
        if not verify_shared_leaf(features, invalid_rows, groups, coefficients):
          raise RuntimeError("theory incumbent failed exhaustive verification")
        status = "sat"
        records.append({
          "iteration": iteration, "status": "sat", "domain": domain,
          "left_weights": left, "right_weights": right,
          "theory_seconds": theory.seconds,
        })
        break
      if theory.status != "infeasible":
        status = f"theory_{domain}_{theory.status}"
        break

      # If every IIS-invalid row stays invalid and every IIS representative
      # remains selected, the same theory remains infeasible.  Force at least
      # one of those Boolean facts to change.
      lhs = gp.quicksum(
        matched[row & (left_count - 1), row >> args.left_width]
        for row in theory.invalid_core
      ) - gp.quicksum(
        variable
        for row in theory.representative_core
        for variable in representative_variables[row]
      )
      master.addConstr(
        lhs >= 1 - 2 * len(theory.representative_core),
        name=f"mixed_iis_cut_{iteration}",
      )
      record = {
        "iteration": iteration, "status": "cut", "domain": domain,
        "left_weights": left, "right_weights": right,
        "invalid_core_size": len(theory.invalid_core),
        "representative_core_size": len(theory.representative_core),
        "theory_seconds": theory.seconds,
      }
      records.append(record)
      if iteration <= 10 or iteration % 25 == 0:
        print(json.dumps(record, separators=(",", ":")), flush=True)
      if iteration % args.checkpoint_every == 0:
        atomic_json(args.output, {
          "format": "cryptoqubo.joint-transducer-benders.v1",
          "status": "running", "modulus": args.modulus,
          "iterations": iteration, "records": records,
        })
  finally:
    master.dispose()
    env.dispose()

  return {
    "format": "cryptoqubo.joint-transducer-benders.v1",
    "status": status,
    "modulus": args.modulus,
    "target": 1,
    "left_width": args.left_width,
    "right_width": args.right_width,
    "left_states": len(args.left_transitions) // 2,
    "right_states": len(args.right_transitions) // 2,
    "left_transitions": args.left_transitions,
    "right_transitions": args.right_transitions,
    "left_emissions": args.left_emissions,
    "right_emissions": args.right_emissions,
    "left_terminal_emissions": args.left_terminal_emissions,
    "right_terminal_emissions": args.right_terminal_emissions,
    "coefficient_bound": args.coefficient_bound,
    "auxiliary_bits": 0,
    "iterations": len(records),
    "elapsed_seconds": time.monotonic() - started,
    "left_weights": list(left) if records else [],
    "right_weights": list(right) if records else [],
    "left_decoder_table": list(left_table),
    "right_decoder_table": list(right_table),
    "coefficients": list(coefficients),
    "verified": status == "sat",
    "records": records,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--left-width", type=int, required=True)
  parser.add_argument("--right-width", type=int, required=True)
  parser.add_argument("--transitions", type=parse_int_tuple, default=(0, 0))
  parser.add_argument("--emissions", type=parse_int_tuple, default=(0, 1))
  parser.add_argument("--terminal-emissions", type=parse_int_tuple)
  parser.add_argument("--left-transitions", type=parse_int_tuple)
  parser.add_argument("--right-transitions", type=parse_int_tuple)
  parser.add_argument("--left-emissions", type=parse_int_tuple)
  parser.add_argument("--right-emissions", type=parse_int_tuple)
  parser.add_argument("--left-terminal-emissions", type=parse_int_tuple)
  parser.add_argument("--right-terminal-emissions", type=parse_int_tuple)
  parser.add_argument("--coefficient-bound", type=int, default=2)
  parser.add_argument("--fix-left-weights", type=parse_int_tuple)
  parser.add_argument("--fix-right-weights", type=parse_int_tuple)
  parser.add_argument("--wall-time", type=float, default=600.0)
  parser.add_argument("--master-timeout", type=float, default=60.0)
  parser.add_argument("--theory-timeout", type=float, default=20.0)
  parser.add_argument("--master-threads", type=int, default=4)
  parser.add_argument("--max-iterations", type=int, default=100000)
  parser.add_argument("--checkpoint-every", type=int, default=10)
  parser.add_argument("--seed", type=int, default=20260813)
  parser.add_argument("--verbose", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  args.left_transitions = args.left_transitions or args.transitions
  args.right_transitions = args.right_transitions or args.transitions
  args.left_emissions = args.left_emissions or args.emissions
  args.right_emissions = args.right_emissions or args.emissions
  args.left_terminal_emissions = (
    args.left_terminal_emissions
    if args.left_terminal_emissions is not None else args.terminal_emissions
  )
  args.right_terminal_emissions = (
    args.right_terminal_emissions
    if args.right_terminal_emissions is not None else args.terminal_emissions
  )
  if args.modulus < 2 or args.left_width < 1 or args.right_width < 1:
    parser.error("modulus and widths must be positive")
  for side in ("left", "right"):
    transitions = getattr(args, f"{side}_transitions")
    emissions = getattr(args, f"{side}_emissions")
    terminal = getattr(args, f"{side}_terminal_emissions")
    if len(transitions) != len(emissions) or len(transitions) % 2:
      parser.error(f"{side} transition/emission tables must have equal even length")
    if terminal is not None and len(terminal) != len(transitions) // 2:
      parser.error(f"{side} terminal emissions must contain one value per state")
  payload = solve(args)
  atomic_json(args.output, payload)
  print(json.dumps({
    "status": payload["status"], "iterations": payload["iterations"],
    "elapsed_seconds": payload["elapsed_seconds"],
    "verified": payload["verified"], "output": str(args.output),
  }))


if __name__ == "__main__":
  main()
