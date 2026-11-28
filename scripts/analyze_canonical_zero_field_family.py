#!/usr/bin/env python3
"""Compare canonical fixed-face zero-field diagnostics across moduli.

The report tests two precise, deliberately limited hypotheses:

* block-Toeplitz plus low-rank residual, using the diagnostics saved by
  ``canonicalize_zero_field_leaf.py``;
* weight-local entries ``J_ij = f(p, block, w_i, w_j)`` within each leaf.

It also compares aligned coupling vectors for pairs with the same width.  The
tests cannot exclude an arbitrary formula that depends on the entire radix or
on a separately generated codebook.  In particular, canonicalizing a stored
fixed face does not canonicalize the nonconvex union of existential-codebook
faces.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np


def weight_local_diagnostic(payload: dict) -> dict:
  matrix = np.asarray(payload["coupling_matrix"], dtype=float)
  left = tuple(map(int, payload["left_basis"]))
  right = tuple(map(int, payload["right_basis"]))
  left_width = len(left)
  groups: dict[tuple[str, int, int], list[float]] = defaultdict(list)
  entries = []
  for first in range(len(matrix)):
    for second in range(first + 1, len(matrix)):
      if first < left_width and second < left_width:
        key = ("LL", left[first], left[second])
      elif first >= left_width and second >= left_width:
        key = (
          "RR", right[first - left_width], right[second - left_width]
        )
      else:
        key = ("LR", left[first], right[second - left_width])
      value = float(matrix[first, second])
      groups[key].append(value)
      entries.append((key, value))
  means = {key: float(np.mean(values)) for key, values in groups.items()}
  residual = np.asarray([
    value - means[key] for key, value in entries
  ])
  values = np.asarray([value for _key, value in entries])
  value_norm = float(np.linalg.norm(values))
  residual_norm = float(np.linalg.norm(residual))
  return {
    "couplings": len(entries),
    "weight_classes": len(groups),
    "residual_frobenius_norm": residual_norm,
    "relative_residual_frobenius": (
      residual_norm / value_norm if value_norm else 0.0
    ),
    "maximum_within_class_range": max(
      (max(values) - min(values) for values in groups.values()), default=0.0
    ),
  }


def analyze(paths: list[Path]) -> dict:
  leaves = []
  for path in paths:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if payload.get("status") != "optimal":
      raise ValueError(f"{path} is not an optimal canonical diagnostic")
    leaves.append(payload)
  leaves.sort(key=lambda payload: int(payload["modulus"]))
  records = []
  for payload in leaves:
    toeplitz = payload["toeplitz_low_rank"]
    records.append({
      "modulus": int(payload["modulus"]),
      "variable_count": int(payload["variable_count"]),
      "objective_l2_squared": float(payload["objective_l2_squared"]),
      "toeplitz_relative_residual": float(
        toeplitz["relative_residual_frobenius"]
      ),
      "toeplitz_residual_rank": int(
        toeplitz["residual_rank_tolerance_1e_8"]
      ),
      "rank_for_90_percent_residual_energy": int(
        toeplitz["rank_for_90_percent_residual_energy"]
      ),
      "rank_for_99_percent_residual_energy": int(
        toeplitz["rank_for_99_percent_residual_energy"]
      ),
      "weight_local": weight_local_diagnostic(payload),
    })
  same_width = []
  by_width: dict[int, list[dict]] = defaultdict(list)
  for payload in leaves:
    by_width[int(payload["variable_count"])].append(payload)
  for variable_count, group in sorted(by_width.items()):
    for first_index in range(len(group)):
      for second_index in range(first_index + 1, len(group)):
        first, second = group[first_index], group[second_index]
        left = np.asarray(first["couplings"], dtype=float)
        right = np.asarray(second["couplings"], dtype=float)
        left_norm, right_norm = np.linalg.norm(left), np.linalg.norm(right)
        same_width.append({
          "moduli": [int(first["modulus"]), int(second["modulus"])],
          "variable_count": variable_count,
          "aligned_cosine_similarity": float(
            left @ right / (left_norm * right_norm)
          ),
          "norm_ratio_second_over_first": float(right_norm / left_norm),
          "relative_aligned_difference": float(
            np.linalg.norm(left - right) / left_norm
          ),
        })
  return {
    "analysis": "canonical fixed-zero-face family comparison",
    "scope_warning": (
      "These tests compare unique representatives of stored zero faces, not "
      "a canonical representative of the existential union of codebook cones."
    ),
    "records": records,
    "same_width_comparisons": same_width,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("sources", nargs="+", type=Path)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  result = analyze(args.sources)
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
