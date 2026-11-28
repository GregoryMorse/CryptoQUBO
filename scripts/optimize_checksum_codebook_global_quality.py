#!/usr/bin/env python3
"""Minimize coefficient range for one fixed lifted checksum codebook.

Unlike the checksum-slice finalizer, this LP imposes every valid and invalid
row of the complete lifted Boolean cube at once.  Its optimum therefore
measures the intrinsic coefficient quality of the selected codebook, without
the confounding effect of a separately chosen dominating checksum penalty.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import bmat, csr_array, eye, vstack

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))
SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
  sys.path.insert(0, str(SCRIPTS))

from analyze_quadratic_zero_rank import checksum_quotient_rows, load_zero_rows
from certify_checksum_quadratic_no_go import feature_matrix, semantic_value


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("artifact", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  payload, original_zero_rows, _semantics = load_zero_rows(args.artifact)
  zero_rows, augmentation = checksum_quotient_rows(
    payload, original_zero_rows
  )
  original_count = int(payload["original_bits"])
  auxiliary_count = int(augmentation["checksum_quotient_width"])
  total = original_count + auxiliary_count
  modulus = int(payload["modulus"])
  target = int(payload["target"])
  left_basis = tuple(map(int, payload["left_basis"]))
  right_basis = tuple(map(int, payload["right_basis"]))
  left_width = len(left_basis)

  rows = tuple(itertools.product((0, 1), repeat=total))
  features = csr_array(feature_matrix(rows), dtype=float)
  thresholds = []
  valid_rows = 0
  for row in rows:
    original = row[:original_count]
    left = semantic_value(original[:left_width], left_basis, modulus)
    right = semantic_value(original[left_width:], right_basis, modulus)
    valid = left * right % modulus == target
    valid_rows += int(valid)
    thresholds.append(0.0 if valid else 1.0)
  thresholds = np.asarray(thresholds)
  zero_features = csr_array(feature_matrix(zero_rows), dtype=float)
  feature_count = features.shape[1]

  # Variables are all QUBO coefficients followed by t=max(abs(coefficient)).
  inequalities = vstack((
    bmat([[-features, csr_array((len(rows), 1))]], format="csr"),
    bmat([[eye(feature_count), -np.ones((feature_count, 1))]], format="csr"),
    bmat([[-eye(feature_count), -np.ones((feature_count, 1))]], format="csr"),
  ), format="csr")
  right_hand = np.r_[
    -thresholds,
    np.zeros(2 * feature_count),
  ]
  equalities = bmat(
    [[zero_features, csr_array((len(zero_rows), 1))]], format="csr"
  )
  objective = np.r_[np.zeros(feature_count), 1.0]
  result = linprog(
    objective,
    A_ub=inequalities,
    b_ub=right_hand,
    A_eq=equalities,
    b_eq=np.zeros(len(zero_rows)),
    bounds=[(None, None)] * feature_count + [(0.0, None)],
    method="highs",
    options={
      "dual_feasibility_tolerance": 1e-9,
      "primal_feasibility_tolerance": 1e-9,
    },
  )
  output = {
    "format": "cryptoqubo.checksum-codebook-global-quality.v1",
    "source": str(args.artifact),
    "status": "optimal" if result.success else "failed",
    "solver_status": int(result.status),
    "solver_message": result.message,
    "modulus": modulus,
    "target": target,
    "original_variables": original_count,
    "auxiliary_variables": auxiliary_count,
    "lifted_rows": len(rows),
    "valid_lifted_rows": valid_rows,
    "invalid_lifted_rows": len(rows) - valid_rows,
    "selected_zero_rows": len(zero_rows),
  }
  if result.success:
    coefficients = result.x[:feature_count]
    energies = np.asarray(features @ coefficients)
    zero_energies = np.asarray(zero_features @ coefficients)
    valid_mask = thresholds == 0
    output.update({
      "minimum_maximum_absolute_coefficient": float(result.x[-1]),
      "maximum_selected_absolute_energy": float(
        np.max(np.abs(zero_energies))
      ),
      "minimum_valid_energy": float(np.min(energies[valid_mask])),
      "minimum_invalid_energy": float(np.min(energies[~valid_mask])),
      "nonzero_coefficients_at_1e_9": int(
        np.count_nonzero(np.abs(coefficients) > 1e-9)
      ),
      "coefficients_flat_order": coefficients.tolist(),
    })
  rendered = json.dumps(output, indent=2)
  print(json.dumps({
    key: value for key, value in output.items()
    if key != "coefficients_flat_order"
  }, indent=2))
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(rendered + "\n", encoding="utf-8")
  if not result.success:
    raise SystemExit(1)


if __name__ == "__main__":
  main()
