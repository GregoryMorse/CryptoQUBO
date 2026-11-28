#!/usr/bin/env python3
"""Measure whether a lifted modular leaf is a simple coefficient recurrence."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def coefficient_matrix(coefficients, variables: int):
  values = tuple(map(int, coefficients))
  h = np.asarray(values[:variables], dtype=object)
  j = np.zeros((variables, variables), dtype=object)
  cursor = variables
  for first in range(variables):
    for second in range(first + 1, variables):
      j[first, second] = j[second, first] = values[cursor]
      cursor += 1
  return h, j, values[-1]


def old_coordinate_map(source, target):
  source_left = len(source["left_basis"])
  source_right = len(source["right_basis"])
  target_left = len(target["left_basis"])
  left_suffix = target_left - source_left
  right_suffix = len(target["right_basis"]) - source_right
  if left_suffix < 0 or right_suffix < 0:
    raise ValueError("target cannot be narrower than source")
  if target["left_basis"][:source_left] != source["left_basis"]:
    raise ValueError("target left radix is not a source prefix")
  if target["right_basis"][:source_right] != source["right_basis"]:
    raise ValueError("target right radix is not a source prefix")
  mapping = list(range(source_left))
  mapping.extend(target_left + index for index in range(source_right))
  new = list(range(source_left, target_left))
  new.extend(range(target_left + source_right,
                   target_left + source_right + right_suffix))
  return mapping, new


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("source", type=Path)
  parser.add_argument("target", type=Path)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  source = json.loads(args.source.read_text(encoding="utf-8"))
  target = json.loads(args.target.read_text(encoding="utf-8"))
  source_n = len(source["left_basis"]) + len(source["right_basis"])
  target_n = len(target["left_basis"]) + len(target["right_basis"])
  source_h, source_j, source_c = coefficient_matrix(
    source["coefficients"], source_n,
  )
  target_h, target_j, target_c = coefficient_matrix(
    target["coefficients"], target_n,
  )
  old, new = old_coordinate_map(source, target)
  source_vector = []
  target_vector = []
  labels = []
  for index, mapped in enumerate(old):
    source_vector.append(int(source_h[index]))
    target_vector.append(int(target_h[mapped]))
    labels.append(f"h{index}")
  for first in range(source_n):
    for second in range(first + 1, source_n):
      source_vector.append(int(source_j[first, second]))
      target_vector.append(int(target_j[old[first], old[second]]))
      labels.append(f"J{first},{second}")
  source_float = np.asarray(source_vector, dtype=np.float64)
  target_float = np.asarray(target_vector, dtype=np.float64)
  scale = float(source_float @ target_float / (source_float @ source_float))
  residual = target_float - scale * source_float
  correlation = float(np.corrcoef(source_float, target_float)[0, 1])
  exact_proportional = all(
    source_vector[0] * target == target_vector[0] * source
    for source, target in zip(source_vector[1:], target_vector[1:])
  ) if source_vector and source_vector[0] else False
  incident = []
  for coordinate in new:
    incident.append(int(target_h[coordinate]))
    incident.extend(
      int(target_j[min(coordinate, other), max(coordinate, other)])
      for other in range(target_n) if other != coordinate
    )
  payload = {
    "source_modulus": source["modulus"],
    "target_modulus": target["modulus"],
    "source_variables": source_n,
    "target_variables": target_n,
    "old_coordinate_map": old,
    "new_coordinates": new,
    "old_core": {
      "least_squares_scale": scale,
      "pearson_correlation": correlation,
      "relative_l2_residual": float(
        np.linalg.norm(residual) / max(np.linalg.norm(target_float), 1e-300)
      ),
      "exactly_proportional": exact_proportional,
      "changed_coefficients": sum(
        source != target for source, target in zip(source_vector, target_vector)
      ),
      "coefficient_count": len(source_vector),
    },
    "new_coordinate_terms": {
      "count_with_duplicates": len(incident),
      "nonzero_with_duplicates": sum(value != 0 for value in incident),
      "maximum_absolute": max(map(abs, incident), default=0),
    },
    "constant": {"source": int(source_c), "target": int(target_c)},
  }
  text = json.dumps(payload, indent=2) + "\n"
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(text, encoding="utf-8")
  print(text, end="")


if __name__ == "__main__":
  main()
