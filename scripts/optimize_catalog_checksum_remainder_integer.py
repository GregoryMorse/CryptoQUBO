#!/usr/bin/env python3
"""Find a strict integer QUBO for a catalog codebook plus parity state.

The selected zero witnesses are the catalog witnesses lifted by

    sum(x) = 2 * binary_value(t) + s.

Every assignment of the original, quotient, and remainder variables is
constrained.  Thus a returned certificate has strict existential semantics;
the arithmetic relation is not assumed as an external side constraint.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import gurobipy as gp
from gurobipy import GRB
import numpy as np
from scipy.sparse import csr_array

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))
SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
  sys.path.insert(0, str(SCRIPTS))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from certify_checksum_quadratic_no_go import feature_matrix


def word_bits(word: int, width: int) -> tuple[int, ...]:
  return tuple((int(word) >> bit) & 1 for bit in range(width))


def extend_catalog_coefficients(coefficients, old_n: int, new_n: int):
  old = list(map(int, coefficients))
  expected = 1 + old_n + old_n * (old_n - 1) // 2
  if len(old) != expected:
    raise ValueError("unexpected catalog coefficient count")
  result = [0] * (1 + new_n + new_n * (new_n - 1) // 2)
  result[:old_n] = old[:old_n]
  old_pair = old_n
  new_pair = new_n
  for left in range(old_n):
    for right in range(left + 1, old_n):
      result[new_pair] = old[old_pair]
      old_pair += 1
      new_pair += 1
    new_pair += new_n - max(old_n, left + 1)
  result[-1] = old[-1]
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--coefficient-bound", type=int, default=100)
  parser.add_argument("--time-limit", type=float, default=3600.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  entry = load_modular_cache(args.cache)[
    (args.modulus, args.target, False)
  ]
  if entry[7]:
    raise ValueError("the catalog leaf must have zero auxiliaries")
  left_width, right_width = map(int, entry[:2])
  original_count = left_width + right_width
  quotient_width = max(1, (original_count // 2).bit_length())
  total_variables = original_count + quotient_width + 1

  def augment(row):
    quotient, remainder = divmod(sum(row), 2)
    return tuple(row) + word_bits(quotient, quotient_width) + (remainder,)

  selected = np.asarray([
    augment(
      word_bits(left_word, left_width)
      + word_bits(right_word, right_width)
    )
    for left_word, right_word, auxiliary_word in entry[5]
    if not auxiliary_word
  ], dtype=np.int8)
  rows = np.asarray([
    word_bits(word, total_variables)
    for word in range(1 << total_variables)
  ], dtype=np.int8)
  original = rows[:, :original_count]
  left_basis = np.asarray(entry[2], dtype=np.int64)
  right_basis = np.asarray(entry[3], dtype=np.int64)
  left_values = original[:, :left_width] @ left_basis
  right_values = original[:, left_width:] @ right_basis
  valid = (
    (left_values * right_values) % args.modulus == args.target
  )
  features = csr_array(feature_matrix(rows), dtype=float)
  selected_features = csr_array(feature_matrix(selected), dtype=float)
  coefficient_count = features.shape[1]
  incumbent = extend_catalog_coefficients(
    entry[6], original_count, total_variables
  )
  incumbent_bound = max(abs(value) for value in incumbent)
  bound = max(args.coefficient_bound, incumbent_bound)

  model = gp.Model("catalog_checksum_remainder_integer")
  model.Params.TimeLimit = args.time_limit
  model.Params.Threads = args.threads
  model.Params.MIPFocus = 1
  model.Params.NumericFocus = 3
  coefficients = model.addMVar(
    coefficient_count, lb=-bound, ub=bound, vtype=GRB.INTEGER,
    name="coefficient",
  )
  maximum = model.addVar(
    lb=0, ub=bound, vtype=GRB.INTEGER, name="maximum_abs_coefficient"
  )
  model.addConstr(coefficients <= maximum)
  model.addConstr(coefficients >= -maximum)
  rhs = (~valid).astype(float)
  model.addMConstr(features, coefficients, GRB.GREATER_EQUAL, rhs)
  model.addMConstr(
    selected_features, coefficients, GRB.EQUAL,
    np.zeros(len(selected)),
  )
  coefficients.Start = np.asarray(incumbent, dtype=float)
  maximum.Start = incumbent_bound
  model.setObjective(maximum, GRB.MINIMIZE)
  started = time.time()
  model.optimize()
  runtime = time.time() - started

  result = {
    "format": "cryptoqubo.catalog-checksum-remainder-integer.v1",
    "modulus": args.modulus,
    "target": args.target,
    "left_basis": list(map(int, entry[2])),
    "right_basis": list(map(int, entry[3])),
    "original_variables": original_count,
    "quotient_variables": quotient_width,
    "remainder_variables": 1,
    "total_variables": total_variables,
    "rows_exhausted": len(rows),
    "selected_zero_witnesses": len(selected),
    "model_status": int(model.Status),
    "solution_count": int(model.SolCount),
    "runtime_seconds": runtime,
    "catalog_incumbent_max_abs_coefficient": incumbent_bound,
  }
  if model.SolCount:
    solution = np.rint(coefficients.X).astype(np.int64)
    energies = np.asarray(features @ solution).reshape(-1)
    selected_energies = np.asarray(
      selected_features @ solution
    ).reshape(-1)
    result.update({
      "max_abs_coefficient": int(np.max(np.abs(solution))),
      "nonzero_coefficients": int(np.count_nonzero(solution)),
      "minimum_valid_energy": int(np.min(energies[valid])),
      "minimum_invalid_energy": int(np.min(energies[~valid])),
      "selected_max_abs_energy": int(np.max(np.abs(selected_energies))),
      "objective_bound": float(model.ObjBound),
      "mip_gap": float(model.MIPGap),
      "coefficients": solution.tolist(),
      "zero_witnesses": [list(map(int, row)) for row in selected],
    })
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    key: value for key, value in result.items()
    if key not in {"coefficients", "zero_witnesses"}
  }, indent=2))


if __name__ == "__main__":
  main()
