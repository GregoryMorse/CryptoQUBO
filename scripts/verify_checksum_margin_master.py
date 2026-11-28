#!/usr/bin/env python3
"""Validate a finite-cut checksum margin-master incumbent."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from analyze_quadratic_zero_rank import checksum_quotient_rows, load_zero_rows
from certify_checksum_quadratic_no_go import feature_matrix, semantic_value


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("artifact", type=Path)
  parser.add_argument("--tolerance", type=float, default=1e-6)
  args = parser.parse_args()

  payload, original_rows, semantics = load_zero_rows(args.artifact)
  rows, _metadata = checksum_quotient_rows(payload, original_rows)
  coefficients = np.asarray(payload["coefficients"], dtype=float)
  features = feature_matrix(rows).astype(float)
  energies = features @ coefficients

  modulus = int(payload["modulus"])
  target = int(payload["target"])
  left_width = len(payload["left_basis"])
  valid = True
  for original, expected in zip(original_rows, semantics):
    left = semantic_value(original[:left_width], payload["left_basis"], modulus)
    right = semantic_value(original[left_width:], payload["right_basis"], modulus)
    valid &= [left, right] == list(expected)
    valid &= left * right % modulus == target

  collision_energies = []
  for path in payload.get("collision_probes", ()):
    probe = json.loads(Path(path).read_text(encoding="utf-8"))
    row = tuple(map(int, probe["first_sampled_collision_row"]))
    collision_energies.append(float(feature_matrix([row])[0] @ coefficients))

  result = {
    "semantic_witnesses_valid": bool(valid),
    "maximum_selected_absolute_energy": float(np.max(np.abs(energies))),
    "collision_energies": collision_energies,
    "finite_master_verified": bool(
      valid
      and np.max(np.abs(energies)) <= args.tolerance
      and all(energy >= 1.0 - args.tolerance for energy in collision_energies)
    ),
  }
  print(json.dumps(result, indent=2))
  if not result["finite_master_verified"]:
    raise SystemExit(1)


if __name__ == "__main__":
  main()
