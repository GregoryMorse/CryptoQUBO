#!/usr/bin/env python3
"""Bottom-up CEGAR with an exposed affine-checksum remainder state.

The ordinary checksum construction fixes the remainder to one constant and
therefore discards most radix representatives.  This enrichment exposes the
remainder as an additional Boolean state coordinate:

    a.x - c = q * quotient + remainder.

For ``q=2`` this costs exactly one state bit and retains every original row.
The script alternates an exact arithmetic-graph margin LP with a joint Gurobi
representative master, accumulating collective Farkas-support rows.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path
import sys
import time

import gurobipy as gp
from gurobipy import GRB
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import bmat, csr_array

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))
SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
  sys.path.insert(0, str(SCRIPTS))

from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem
from certify_checksum_quadratic_no_go import feature_matrix


def parse_basis(text: str) -> tuple[int, ...]:
  basis = tuple(int(value) for value in text.split(",") if value)
  if not basis:
    raise argparse.ArgumentTypeError("basis cannot be empty")
  return basis


def feature_tuple(row):
  row = tuple(map(int, row))
  return (
    row
    + tuple(
      row[left] * row[right]
      for left in range(len(row))
      for right in range(left + 1, len(row))
    )
    + (1,)
  )


def energy_expression(coefficients, feature):
  return gp.quicksum(
    coefficients[index] for index, value in enumerate(feature) if value
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--left-basis", type=parse_basis, required=True)
  parser.add_argument("--right-basis", type=parse_basis)
  parser.add_argument("--checksum-prime", type=int, default=2)
  parser.add_argument(
    "--omit-quotient", action="store_true",
    help="expose only the remainder state (one auxiliary for q=2)",
  )
  parser.add_argument(
    "--full-cube", action="store_true",
    help="constrain every added-variable setting, not only the checksum graph",
  )
  parser.add_argument("--iterations", type=int, default=30)
  parser.add_argument("--coefficient-bound", type=float, default=30.0)
  parser.add_argument("--master-time-limit", type=float, default=300.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=41100)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  if args.checksum_prime != 2:
    parser.error("the current exact state encoding supports q=2")
  right_basis = args.right_basis or args.left_basis
  problem = ExistentialModularMultiplicationProblem(
    args.modulus, args.target, args.left_basis, right_basis
  )
  original_count = problem.n
  checksum_coefficients = (1,) * original_count
  checksum_constant = 0
  q = args.checksum_prime
  maximum_total = sum(checksum_coefficients)
  quotient_width = (
    0 if args.omit_quotient
    else max(1, (maximum_total // q).bit_length())
  )
  remainder_width = 1

  def augment(original):
    total = sum(
      coefficient * bit
      for coefficient, bit in zip(checksum_coefficients, original)
    ) - checksum_constant
    quotient, remainder = divmod(total, q)
    return tuple(original) + tuple(
      (quotient >> bit) & 1 for bit in range(quotient_width)
    ) + (remainder,)

  groups = problem.semantic_groups()
  semantics = tuple(sorted(groups))
  candidates = tuple(
    tuple(augment(original) for original in groups[semantic])
    for semantic in semantics
  )
  selected = tuple(choices[0] for choices in candidates)
  total_variables = len(selected[0])
  feature_count = 1 + total_variables * (total_variables + 1) // 2

  graph_rows = []
  graph_valid = []
  if args.full_cube:
    for row in itertools.product((0, 1), repeat=total_variables):
      graph_rows.append(tuple(row))
      graph_valid.append(problem.is_valid(row[:original_count]))
  else:
    for original in itertools.product((0, 1), repeat=original_count):
      graph_rows.append(augment(original))
      graph_valid.append(problem.is_valid(original))
  graph_features = csr_array(feature_matrix(graph_rows), dtype=float)
  graph_valid = np.asarray(graph_valid, dtype=bool)
  invalid_count = int(np.count_nonzero(~graph_valid))
  valid_count = int(np.count_nonzero(graph_valid))

  cut_bank: dict[tuple[int, ...], str] = {}
  seen_codebooks = set()
  history = []
  final_coefficients = None
  status = "iteration_limit"
  started = time.time()
  for iteration in range(1, args.iterations + 1):
    signature = tuple(selected)
    if signature in seen_codebooks:
      status = "repeated_codebook"
      break
    seen_codebooks.add(signature)
    selected_features = csr_array(feature_matrix(selected), dtype=float)

    invalid_block = bmat([
      [-graph_features[~graph_valid], np.ones((invalid_count, 1))]
    ], format="csr")
    valid_block = bmat([
      [-graph_features[graph_valid], np.zeros((valid_count, 1))]
    ], format="csr")
    inequalities = csr_array(
      np.empty((0, feature_count + 1)), dtype=float
    )
    inequalities = bmat([[invalid_block], [valid_block]], format="csr")
    equalities = bmat([
      [selected_features, csr_array((len(selected), 1))]
    ], format="csr")
    objective = np.r_[np.zeros(feature_count), -1.0]
    lp = linprog(
      objective,
      A_ub=inequalities,
      b_ub=np.zeros(invalid_count + valid_count),
      A_eq=equalities,
      b_eq=np.zeros(len(selected)),
      bounds=[(-1.0, 1.0)] * feature_count + [(None, None)],
      method="highs",
      options={
        "dual_feasibility_tolerance": 1e-9,
        "primal_feasibility_tolerance": 1e-9,
      },
    )
    margin = float(lp.x[-1]) if lp.success else None
    record = {
      "iteration": iteration,
      "margin_lp_status": int(lp.status),
      "margin": margin,
      "cut_bank_rows_before": len(cut_bank),
    }
    history.append(record)
    if lp.success and margin is not None and margin > 1e-8:
      status = "positive_exact_graph_margin"
      final_coefficients = lp.x[:feature_count].tolist()
      break
    if not lp.success:
      status = "margin_lp_failed"
      break

    duals = np.asarray(lp.ineqlin.marginals)
    support = np.flatnonzero(np.abs(duals) > 1e-8)
    new_cuts = 0
    for index in support:
      if index < invalid_count:
        row = tuple(graph_rows[np.flatnonzero(~graph_valid)[int(index)]])
        kind = "invalid_margin"
      else:
        offset = int(index) - invalid_count
        row = tuple(graph_rows[np.flatnonzero(graph_valid)[offset]])
        kind = "valid_nonnegative"
      if row not in cut_bank:
        cut_bank[row] = kind
        new_cuts += 1
    record["dual_support_rows"] = len(support)
    record["new_cut_rows"] = new_cuts
    if not new_cuts:
      status = "stalled_no_new_cuts"
      break

    model = gp.Model(f"checksum_remainder_state_i{iteration}")
    model.Params.OutputFlag = 0
    model.Params.TimeLimit = args.master_time_limit
    model.Params.Threads = args.threads
    model.Params.Seed = args.seed + iteration
    model.Params.MIPFocus = 1
    model.Params.Presolve = 2
    model.Params.NumericFocus = 3
    model.Params.FeasibilityTol = 1e-9
    model.Params.IntFeasTol = 1e-9
    coefficients = model.addVars(
      feature_count,
      lb=-args.coefficient_bound,
      ub=args.coefficient_bound,
      vtype=GRB.CONTINUOUS,
      name="coefficient",
    )
    selectors = []
    for fiber, choices in enumerate(candidates):
      choose = model.addVars(
        len(choices), vtype=GRB.BINARY, name=f"choose_{fiber}"
      )
      model.addConstr(choose.sum() == 1)
      for choice, row in enumerate(choices):
        model.addGenConstrIndicator(
          choose[choice], True,
          energy_expression(coefficients, feature_tuple(row)),
          GRB.EQUAL, 0.0,
        )
      selectors.append(choose)
    for row, kind in cut_bank.items():
      model.addConstr(
        energy_expression(coefficients, feature_tuple(row))
        >= (1.0 if kind == "invalid_margin" else 0.0)
      )
    model.setObjective(0.0, GRB.MINIMIZE)
    master_started = time.time()
    model.optimize()
    record["master_runtime_seconds"] = time.time() - master_started
    record["master_status"] = int(model.Status)
    record["cut_bank_rows_after"] = len(cut_bank)
    if model.SolCount == 0:
      status = (
        "master_infeasible" if model.Status == GRB.INFEASIBLE
        else "master_no_incumbent"
      )
      break
    selected = tuple(
      choices[max(range(len(choices)), key=lambda choice: choose[choice].X)]
      for choices, choose in zip(candidates, selectors)
    )

  zero_witnesses = []
  for semantic, row in zip(semantics, selected):
    zero_witnesses.append({
      "semantic": list(semantic),
      "original": list(row[:original_count]),
      "quotient": list(row[
        original_count:original_count + quotient_width
      ]),
      "remainder_state": int(row[-1]),
    })
  result = {
    "format": "cryptoqubo.checksum-remainder-state-cegar.v1",
    "status": status,
    "runtime_seconds": time.time() - started,
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "original_variables": original_count,
    "quotient_variables": quotient_width,
    "remainder_state_variables": remainder_width,
    "total_variables": total_variables,
    "quadratic_features": feature_count,
    "semantic_fibers": len(semantics),
    "representative_candidates": sum(map(len, candidates)),
    "minimum_candidates_per_fiber": min(map(len, candidates)),
    "maximum_candidates_per_fiber": max(map(len, candidates)),
    "verification_domain": "full_cube" if args.full_cube else "checksum_graph",
    "verification_rows": len(graph_rows),
    "valid_verification_rows": valid_count,
    "invalid_verification_rows": invalid_count,
    "iterations_completed": len(history),
    "distinct_codebooks": len(seen_codebooks),
    "final_cut_bank_rows": len(cut_bank),
    "history": history,
    "checksum": {
      "prime": q,
      "constant": checksum_constant,
      "coefficients": list(checksum_coefficients),
      "quotient_omitted": args.omit_quotient,
      "relation": (
        "remainder=(sum(coefficients*x)-constant) mod q"
        if args.omit_quotient else
        "sum(coefficients*x)-constant=q*quotient+remainder"
      ),
    },
    "coefficients_flat_order": final_coefficients,
    "zero_witnesses": zero_witnesses,
  }
  rendered = json.dumps(result, indent=2)
  print(json.dumps({
    key: value for key, value in result.items()
    if key not in ("coefficients_flat_order", "zero_witnesses", "history")
  }, indent=2))
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(rendered + "\n", encoding="utf-8")


if __name__ == "__main__":
  main()
