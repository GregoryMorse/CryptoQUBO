#!/usr/bin/env python3
"""Minimize coefficient infinity norm for a fixed remainder-state codebook."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_array, hstack, vstack

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))
SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
  sys.path.insert(0, str(SCRIPTS))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  _features,
  verify_existential_modular_multiplication_qubo,
)


def bits(word: int, width: int) -> tuple[int, ...]:
  return tuple((word >> index) & 1 for index in range(width))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("checkpoint", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  payload = json.loads(args.checkpoint.read_text(encoding="utf-8"))
  problem = ExistentialModularMultiplicationProblem(
    int(payload["modulus"]), int(payload["target"]),
    tuple(map(int, payload["left_basis"])),
    tuple(map(int, payload["right_basis"])),
  )
  auxiliary_bits = (
    int(payload["quotient_variables"])
    + int(payload["remainder_state_variables"])
  )
  total_variables = problem.n + auxiliary_bits
  rows = np.asarray([
    bits(word, total_variables) for word in range(1 << total_variables)
  ], dtype=np.int8)
  original = rows[:, :problem.n]
  left = original[:, :len(problem.left_basis)] @ np.asarray(problem.left_basis)
  right = original[:, len(problem.left_basis):] @ np.asarray(problem.right_basis)
  valid = (left * right) % problem.modulus == problem.target
  selected = np.asarray([
    tuple(map(int, witness["original"]))
    + tuple(map(int, witness["auxiliary"]))
    for witness in payload["zero_witnesses"]
  ], dtype=np.int8)
  features = csr_array(np.asarray([
    _features(tuple(row[:problem.n]), tuple(row[problem.n:]))
    for row in rows
  ], dtype=float))
  selected_features = csr_array(np.asarray([
    _features(tuple(row[:problem.n]), tuple(row[problem.n:]))
    for row in selected
  ], dtype=float))
  coefficient_count = features.shape[1]
  objective = np.zeros(coefficient_count + 1)
  objective[-1] = 1.0
  energy_constraints = hstack([
    -features, csr_array((len(rows), 1))
  ], format="csr")
  identity = csr_array(np.eye(coefficient_count))
  bound_positive = hstack([
    identity, -csr_array(np.ones((coefficient_count, 1)))
  ], format="csr")
  bound_negative = hstack([
    -identity, -csr_array(np.ones((coefficient_count, 1)))
  ], format="csr")
  inequalities = vstack([
    energy_constraints, bound_positive, bound_negative
  ], format="csr")
  rhs = np.concatenate([
    -(~valid).astype(float),
    np.zeros(2 * coefficient_count),
  ])
  equalities = hstack([
    selected_features, csr_array((len(selected), 1))
  ], format="csr")
  result = linprog(
    objective,
    A_ub=inequalities,
    b_ub=rhs,
    A_eq=equalities,
    b_eq=np.zeros(len(selected)),
    bounds=[(None, None)] * coefficient_count + [(0.0, None)],
    method="highs",
    options={
      "dual_feasibility_tolerance": 1e-9,
      "primal_feasibility_tolerance": 1e-9,
    },
  )
  output = {
    "format": "cryptoqubo.remainder-state-fixed-codebook-linf.v1",
    "source": str(args.checkpoint),
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "total_variables": total_variables,
    "rows_exhausted": len(rows),
    "selected_zero_witnesses": len(selected),
    "lp_status": int(result.status),
    "lp_success": bool(result.success),
    "lp_message": result.message,
  }
  if result.success:
    coefficients = np.asarray(result.x[:-1])
    verified, message, _ = verify_existential_modular_multiplication_qubo(
      problem, coefficients, auxiliary_bits, tolerance=1e-6
    )
    energies = np.asarray(features @ coefficients).reshape(-1)
    output.update({
      "maximum_absolute_coefficient": float(result.x[-1]),
      "nonzero_coefficients": int(np.count_nonzero(np.abs(coefficients) > 1e-8)),
      "minimum_valid_energy": float(np.min(energies[valid])),
      "minimum_invalid_energy": float(np.min(energies[~valid])),
      "verification_success": bool(verified),
      "verification_message": message,
      "coefficients": coefficients.tolist(),
    })
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    key: value for key, value in output.items() if key != "coefficients"
  }, indent=2))


if __name__ == "__main__":
  main()
