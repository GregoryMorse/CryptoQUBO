#!/usr/bin/env python3
"""Refit coefficients for a fixed checksum-master representative selection."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from analyze_quadratic_zero_rank import checksum_quotient_rows, load_zero_rows
from certify_checksum_quadratic_no_go import feature_matrix


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("artifact", type=Path)
  parser.add_argument("--coefficient-bound", type=float, default=1000.0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  payload, original_rows, _semantics = load_zero_rows(args.artifact)
  rows, _metadata = checksum_quotient_rows(payload, original_rows)
  zero_features = feature_matrix(rows).astype(float)
  collision_rows = []
  for path in payload["collision_probes"]:
    probe = json.loads(Path(path).read_text(encoding="utf-8"))
    collision_rows.append(tuple(map(int, probe["first_sampled_collision_row"])))
  collision_features = feature_matrix(collision_rows).astype(float)

  result = linprog(
    np.zeros(zero_features.shape[1]),
    A_ub=-collision_features,
    b_ub=-np.ones(len(collision_features)),
    A_eq=zero_features,
    b_eq=np.zeros(len(zero_features)),
    bounds=[(-args.coefficient_bound, args.coefficient_bound)] * zero_features.shape[1],
    method="highs",
    options={
      "dual_feasibility_tolerance": 1e-9,
      "primal_feasibility_tolerance": 1e-9,
    },
  )
  output = dict(payload)
  output["coefficient_refit"] = {
    "status": int(result.status),
    "message": result.message,
    "success": bool(result.success),
    "coefficient_bound": args.coefficient_bound,
  }
  if result.success:
    coefficients = np.asarray(result.x)
    zero_energies = zero_features @ coefficients
    collision_energies = collision_features @ coefficients
    output["coefficients"] = coefficients.tolist()
    output["coefficient_refit"].update({
      "maximum_selected_absolute_energy": float(np.max(np.abs(zero_energies))),
      "collision_energies": collision_energies.tolist(),
      "maximum_absolute_coefficient": float(np.max(np.abs(coefficients))),
    })
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(output["coefficient_refit"], indent=2))
  if not result.success:
    raise SystemExit(1)


if __name__ == "__main__":
  main()
