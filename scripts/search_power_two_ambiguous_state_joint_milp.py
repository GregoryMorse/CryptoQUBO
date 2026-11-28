#!/usr/bin/env python3
"""Jointly synthesize a dyadic ambiguous-state codebook and ideal QUBO.

The SAT/LP CEGAR engine learns one infeasible codebook at a time.  This model
instead places the representative choices and the complete quadratic
separator in one losslessly normalized Gurobi MILP.  It therefore searches
the actual nonlinear, set-valued radix relation; it does not impose the
stronger Sidon/plane-free condition as a surrogate objective.

For a nonzero nonnegative QUBO, divide its spin form by its positive cube
average.  The constant is then one and every field/coupling lies in [-1, 1].
This makes the continuous coefficient bounds lossless.  A positive optimized
margin is equivalent to an ideal QUBO for one selected word in every input
fiber.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import bmat, coo_array, csr_array


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = Path(__file__).resolve().parent
for directory in (ROOT, SCRIPTS):
  if str(directory) not in sys.path:
    sys.path.insert(0, str(directory))

from search_complement_modular_qubo import _integerize
from search_power_two_ambiguous_state_cegar import (
  AmbiguousStateCodebook,
  parse_basis,
)
from search_radix_multiplication_joint_milp import (
  spin_feature_matrix,
  spin_to_boolean_qubo,
)


def save(path: Path, payload: dict[str, object]) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def parse_integer_tuple(text: str) -> tuple[int, ...]:
  return tuple(int(item) for item in text.split(",") if item)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("exponent", type=int)
  parser.add_argument("--state-basis", type=parse_basis, required=True)
  parser.add_argument("--affine-constant", type=int, default=1)
  parser.add_argument(
    "--affine-weights",
    type=parse_integer_tuple,
    help=(
      "full-modulus affine shell coefficients; omitted uses the standard "
      "binary inverse shell"
    ),
  )
  parser.add_argument("--timeout", type=float, default=3600)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=32)
  parser.add_argument("--nodefile-start-gb", type=float, default=4)
  parser.add_argument("--seed", type=int, default=41101)
  parser.add_argument("--heuristics", type=float, default=0.5)
  parser.add_argument("--positive-margin-stop", type=float, default=1e-5)
  parser.add_argument("--required-margin", type=float)
  parser.add_argument("--node-limit", type=float)
  parser.add_argument("--verbose", action="store_true")
  parser.add_argument("--checkpoint", type=Path, required=True)
  args = parser.parse_args()
  if (
      args.timeout <= 0 or args.threads < 1
      or args.positive_margin_stop <= 0
      or (args.required_margin is not None and args.required_margin <= 0)
  ):
    parser.error("timeouts, threads, and margins must be positive")

  try:
    import gurobipy as gp
  except ImportError as error:
    raise RuntimeError("gurobipy is required for the joint model") from error

  codebook = AmbiguousStateCodebook(
    args.exponent,
    args.state_basis,
    args.seed,
    args.affine_constant,
    args.affine_weights,
  )
  row_count = 1 << codebook.width
  words = np.arange(row_count, dtype=np.uint64)
  shifts = np.arange(codebook.width, dtype=np.uint64)
  bits = ((words[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  features = spin_feature_matrix(bits)
  feature_count = features.shape[1]

  valid_rows = tuple(
    row for rows in codebook.rows_by_group for row in rows
  )
  group_rows = tuple(
    group
    for group, rows in enumerate(codebook.rows_by_group)
    for _row in rows
  )
  group_matrix = coo_array(
    (
      np.ones(len(valid_rows), dtype=np.int8),
      (np.asarray(group_rows), np.arange(len(valid_rows))),
    ),
    shape=(len(codebook.rows_by_group), len(valid_rows)),
  ).tocsr()
  arithmetic_valid = np.zeros(row_count, dtype=bool)
  arithmetic_valid[np.asarray(valid_rows, dtype=int)] = True
  invalid = (~arithmetic_valid).astype(np.int8)

  model = gp.Model("normalized_joint_dyadic_state")
  model.Params.OutputFlag = int(args.verbose)
  model.Params.MIPGap = 0.0
  model.Params.MIPFocus = 1
  model.Params.Heuristics = args.heuristics
  model.Params.IntegralityFocus = 1
  model.Params.NumericFocus = 2
  tolerance = max(1e-9, min(1e-7, args.positive_margin_stop / 10))
  model.Params.FeasibilityTol = tolerance
  model.Params.OptimalityTol = tolerance
  model.Params.IntFeasTol = tolerance
  model.Params.Symmetry = 2
  model.Params.Seed = args.seed
  model.Params.Threads = args.threads
  model.Params.TimeLimit = args.timeout
  model.Params.NodefileStart = args.nodefile_start_gb
  model.Params.SoftMemLimit = args.soft_memory_limit_gb
  if args.node_limit is not None:
    model.Params.NodeLimit = args.node_limit
  optimize_margin = args.required_margin is None
  if optimize_margin:
    model.Params.BestObjStop = args.positive_margin_stop

  continuous = model.addMVar(
    feature_count + int(optimize_margin),
    lb=(
      np.r_[np.full(feature_count, -1.0), 0.0]
      if optimize_margin else np.full(feature_count, -1.0)
    ),
    ub=(
      np.r_[np.full(feature_count, 1.0), 2.0]
      if optimize_margin else np.full(feature_count, 1.0)
    ),
    name="continuous",
  )
  selectors = model.addMVar(
    len(valid_rows), vtype=gp.GRB.BINARY, name="representative"
  )

  global_matrix = (
    bmat([[csr_array(features), csr_array(-invalid[:, None])]], format="csr")
    if optimize_margin else csr_array(features)
  )
  global_rhs = (
    np.full(row_count, -1.0)
    if optimize_margin
    else np.full(row_count, -1.0) + invalid * args.required_margin
  )
  model.addMConstr(
    global_matrix, continuous, gp.GRB.GREATER_EQUAL, global_rhs,
    name="global_nonnegative_and_margin",
  )
  model.addMConstr(
    group_matrix, selectors, gp.GRB.EQUAL,
    np.ones(len(codebook.rows_by_group)),
    name="one_representative_per_input",
  )

  valid_features = csr_array(features[np.asarray(valid_rows, dtype=int)])
  coefficient_variables = [
    continuous[index].item() for index in range(feature_count)
  ]
  for option in range(len(valid_rows)):
    start, end = valid_features.indptr[option:option + 2]
    expression = gp.LinExpr(
      valid_features.data[start:end].tolist(),
      [coefficient_variables[int(column)]
       for column in valid_features.indices[start:end]],
    )
    model.addGenConstrIndicator(
      selectors[option].item(), True, expression, gp.GRB.EQUAL, -1.0,
      name=f"selected_zero_{option}",
    )
  model.setObjective(
    continuous[feature_count] if optimize_margin else 0.0,
    gp.GRB.MAXIMIZE if optimize_margin else gp.GRB.MINIMIZE,
  )
  model.optimize()

  status_names = {
    gp.GRB.OPTIMAL: "optimal",
    gp.GRB.TIME_LIMIT: "timeout",
    gp.GRB.INFEASIBLE: "unsat",
    gp.GRB.INF_OR_UNBD: "infeasible_or_unbounded",
    gp.GRB.MEM_LIMIT: "memory_limit",
    gp.GRB.NODE_LIMIT: "node_limit",
    gp.GRB.USER_OBJ_LIMIT: "positive_margin_found",
    gp.GRB.INTERRUPTED: "interrupted",
  }
  status = status_names.get(model.Status, f"gurobi_{model.Status}")
  margin = None
  selected_rows: tuple[int, ...] = ()
  coefficients: tuple[int, ...] = ()
  verified = False
  verification = "no positive-margin incumbent"
  if model.SolCount:
    margin = (
      float(continuous[feature_count].X)
      if optimize_margin else float(args.required_margin)
    )
  if margin is not None and margin > 1e-10:
    selected_rows = tuple(
      valid_rows[int(group_matrix.indices[
        max(
          range(group_matrix.indptr[group], group_matrix.indptr[group + 1]),
          key=lambda position: selectors[
            int(group_matrix.indices[position])
          ].X,
        )
      ])]
      for group in range(len(codebook.rows_by_group))
    )
    boolean_coefficients = spin_to_boolean_qubo(
      tuple(float(continuous[index].X) for index in range(feature_count)),
      codebook.width,
    )
    # Re-solve the selected fixed codebook in Boolean coordinates before
    # integerization; this removes numerical branch-and-bound tolerances.
    primal = codebook.primal(selected_rows)
    if primal.status == 0:
      coefficients = _integerize(primal.x)
      verified, verification = codebook.verify(coefficients)
      if verified:
        status = "sat"
      else:
        coefficients = ()
        status = "numerical_candidate"
    else:
      verification = "selected numerical codebook failed exact LP recovery"
      status = "numerical_candidate"
    # Retain this calculation as a consistency diagnostic in the payload.
    normalized_boolean_max = max(map(abs, boolean_coefficients[:-1]), default=0)
  else:
    normalized_boolean_max = None
    if model.Status == gp.GRB.OPTIMAL:
      status = "unsat"

  payload = {
    "format": "cryptoqubo.power-two-ambiguous-state-joint-milp.v1",
    "search": "losslessly-normalized-joint-gurobi-milp",
    "exponent": args.exponent,
    "state_modulus": codebook.modulus,
    "input_width": codebook.input_width,
    "state_basis": list(args.state_basis),
    "affine_constant": args.affine_constant,
    "affine_weights": (
      list(args.affine_weights) if args.affine_weights is not None else None
    ),
    "state_coordinates": codebook.output_width,
    "information_state_width": args.exponent - 6,
    "exposure_overhead": codebook.output_width - (args.exponent - 6),
    "total_tile_variables": codebook.width,
    "input_fibers": len(codebook.rows_by_group),
    "representatives_per_fiber": sorted({
      len(rows) for rows in codebook.rows_by_group
    }),
    "candidate_representatives": len(valid_rows),
    "global_rows": row_count,
    "spin_features": feature_count,
    "status": status,
    "normalized_margin": margin,
    "required_margin": args.required_margin,
    "normalized_boolean_max_abs": normalized_boolean_max,
    "best_bound": float(model.ObjBound),
    "mip_gap": float(model.MIPGap) if model.SolCount else None,
    "nodes": float(model.NodeCount),
    "runtime": float(model.Runtime),
    "selected_rows": list(selected_rows),
    "coefficients": list(coefficients),
    "verified": verified,
    "verification": verification,
  }
  save(args.checkpoint, payload)
  model.dispose()
  print(json.dumps(payload), flush=True)


if __name__ == "__main__":
  main()
