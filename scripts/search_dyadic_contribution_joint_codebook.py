#!/usr/bin/env python3
"""Jointly synthesize all five radix weights, chart, and r=10 QUBO."""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import evaluate_qubo  # noqa: E402
from scripts.search_dyadic_contribution_codebook import _target  # noqa: E402
from scripts.search_dyadic_contribution_stripped import _lift  # noqa: E402


def _bits(value: int, width: int) -> tuple[int, ...]:
  return tuple((value >> shift) & 1 for shift in range(width - 1, -1, -1))


def _features(bits: tuple[int, ...]) -> tuple[int, ...]:
  return (
    1,
    *bits,
    *(bits[i] * bits[j]
      for i in range(len(bits)) for j in range(i + 1, len(bits))),
  )


def _integerize(values: tuple[float, ...]) -> tuple[int, ...]:
  fractions = tuple(Fraction(value).limit_denominator(1_000_000)
                    for value in values)
  denominator = math.lcm(*(value.denominator for value in fractions))
  integers = tuple(value.numerator * (denominator // value.denominator)
                   for value in fractions)
  divisor = math.gcd(*integers)
  return tuple(value // divisor for value in integers) if divisor else integers


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--bound", type=int, default=4096)
  parser.add_argument("--timeout", type=float, default=1800)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--integer", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  import gurobipy as gp
  from gurobipy import GRB

  _table, codes, _seeds, offset, inputs, _states = _target()
  if any(codes[row] != codes[row & 63] for row in range(512)):
    raise AssertionError("free-port check failed")
  state_bits = tuple(_bits(state, 5) for state in range(32))
  features = {
    (input_word, state): _features((*_bits(input_word, 6), *state_bits[state]))
    for input_word in range(64) for state in range(32)
  }

  start = time.monotonic()
  model = gp.Model("dyadic_contribution_joint_codebook")
  model.Params.OutputFlag = 1
  model.Params.TimeLimit = args.timeout
  model.Params.Threads = args.threads
  model.Params.Seed = args.seed
  model.Params.MIPGap = 0
  model.Params.MIPFocus = 1
  model.Params.Symmetry = 2
  weights = model.addVars(5, lb=0, ub=15, vtype=GRB.INTEGER, name="weight")
  for variable in weights.values():
    variable.BranchPriority = 100
  for index in range(4):
    model.addConstr(weights[index] <= weights[index + 1],
                    name=f"weight_order_{index}")
  coefficient_type = GRB.INTEGER if args.integer else GRB.CONTINUOUS
  q = model.addVars(67, lb=-args.bound, ub=args.bound,
                    vtype=coefficient_type, name="q")

  # residue[state,residue] is a shared decoder for the 32 five-bit words.
  residue = model.addVars(32, 16, vtype=GRB.BINARY, name="residue")
  for variable in residue.values():
    variable.BranchPriority = 50
  quotient = model.addVars(32, lb=0, ub=4, vtype=GRB.INTEGER, name="quotient")
  for state in range(32):
    model.addConstr(gp.quicksum(residue[state, r] for r in range(16)) == 1,
                    name=f"one_residue_{state}")
    model.addConstr(
      gp.quicksum(state_bits[state][i] * weights[i] for i in range(5))
      == gp.quicksum(r * residue[state, r] for r in range(16))
         + 16 * quotient[state],
      name=f"decode_{state}",
    )
  # All sixteen contribution residues must be represented.  This also follows
  # from semantic coverage, but stating it directly strengthens presolve.
  for r in range(16):
    model.addConstr(gp.quicksum(residue[state, r] for state in range(32)) >= 1,
                    name=f"residue_covered_{r}")

  selected = model.addVars(64, 32, vtype=GRB.BINARY, name="selected")
  for variable in selected.values():
    variable.BranchPriority = 10

  def energy(input_word: int, state: int):
    return gp.quicksum(
      value * q[index]
      for index, value in enumerate(features[input_word, state]) if value
    )

  for input_word in range(64):
    expected = codes[input_word]
    # Selecting exactly one is lossless: any feasible QUBO has at least one
    # valid zero representative, and the master may designate an arbitrary one.
    # Equality removes the huge symmetry from designating several at once.
    model.addConstr(gp.quicksum(selected[input_word, state]
                               for state in range(32)) == 1,
                    name=f"semantic_covered_{input_word}")
    for state in range(32):
      expression = energy(input_word, state)
      # Matching rows may be zero; every nonmatching row has the unit gap.
      model.addConstr(expression >= 1 - residue[state, expected],
                      name=f"energy_{input_word}_{state}")
      model.addConstr(selected[input_word, state]
                      <= residue[state, expected],
                      name=f"selected_valid_{input_word}_{state}")
      model.addGenConstrIndicator(
        selected[input_word, state], True, expression == 0,
        name=f"selected_zero_{input_word}_{state}",
      )

  model.setObjective(0.0, GRB.MINIMIZE)
  model.optimize()

  status = {
    GRB.OPTIMAL: "relaxation_sat" if not args.integer else "sat",
    GRB.INFEASIBLE: "unsat_within_bound",
    GRB.TIME_LIMIT: "unknown",
    GRB.INTERRUPTED: "unknown",
  }.get(model.Status, f"gurobi_status_{model.Status}")
  found_weights = reduced = full = None
  verified = False
  if model.SolCount:
    found_weights = tuple(int(round(weights[i].X)) for i in range(5))
    raw = tuple(float(q[i].X) for i in range(67))
    candidate = (tuple(int(round(value)) for value in raw)
                 if args.integer else _integerize(raw))
    full_candidate = _lift(candidate)
    decoded = tuple(sum(weight * bit for weight, bit
                        in zip(found_weights, state_bits[state])) % 16
                    for state in range(32))
    good = True
    for input_word in range(512):
      zero = False
      for state in range(32):
        value = evaluate_qubo(
          full_candidate, (*_bits(input_word, 9), *state_bits[state])
        )
        valid = decoded[state] == codes[input_word]
        if value < 0 or (not valid and value < 1):
          good = False
          break
        zero |= valid and value == 0
      if not good or not zero:
        good = False
        break
    if good:
      reduced, full, verified, status = candidate, full_candidate, True, "sat"
    else:
      status = "relaxation_sat_unrationalized"

  payload = {
    "format": "cryptoqubo.dyadic-contribution-joint-codebook.v1",
    "status": status,
    "verified": verified,
    "integer_coefficients_requested": args.integer,
    "coefficient_bound": args.bound,
    "weights_mod16": list(found_weights) if found_weights else None,
    "decoder_state_weights": (
      [64 * weight for weight in found_weights] if found_weights else None
    ),
    "total_logical_variables": 23,
    "radix_variables": 23,
    "auxiliary_variables": 0,
    "decoder_offset": offset,
    "decoder_input_weights": [signal.weight for signal in reversed(inputs)],
    "reduced_coefficients": list(reduced) if reduced is not None else None,
    "coefficients": list(full) if full is not None else None,
    "maximum_absolute_coefficient": (
      max(map(abs, full)) if full is not None else None
    ),
    "nnz": sum(value != 0 for value in full) if full is not None else None,
    "gurobi_status": model.Status,
    "solution_count": model.SolCount,
    "node_count": model.NodeCount,
    "runtime_seconds": model.Runtime,
    "elapsed_seconds": time.monotonic() - start,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "weights_mod16", "maximum_absolute_coefficient",
    "nnz", "node_count", "runtime_seconds",
  )}))


if __name__ == "__main__":
  main()
