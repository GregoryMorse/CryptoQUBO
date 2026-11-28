#!/usr/bin/env python3
"""Recover and structurally analyze the direct binary-square QUBOs."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import hstack, identity

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo
from sat_qubo.binary_square import (
  KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS,
  binary_square_auxiliary_columns,
  binary_square_relation_table,
  binary_square_semantic_bits,
  square_column_trace,
)


def _anf(values: list[int]) -> tuple[int, ...]:
  coefficients = values[:]
  width = (len(values) - 1).bit_length()
  for bit in range(width):
    for mask in range(1 << width):
      if mask & (1 << bit):
        coefficients[mask] ^= coefficients[mask ^ (1 << bit)]
  return tuple(mask for mask, value in enumerate(coefficients) if value)


def _monomial(mask: int) -> str:
  factors = [
    f"x{bit}" for bit in range(mask.bit_length()) if mask & (1 << bit)
  ]
  return "*".join(factors) if factors else "1"


def _minimum_xor_expression(
  feature_matrix: np.ndarray,
  values: np.ndarray,
  labels: list[str],
  timeout: float,
) -> list[str] | None:
  feature_count = feature_matrix.shape[1]
  constraints = hstack((
    feature_matrix,
    -2 * identity(len(feature_matrix), format="csc", dtype=np.int8),
  ), format="csc")
  result = milp(
    np.r_[np.ones(feature_count), np.zeros(len(feature_matrix))],
    integrality=np.ones(feature_count + len(feature_matrix)),
    bounds=Bounds(
      np.zeros(feature_count + len(feature_matrix)),
      np.r_[
        np.ones(feature_count),
        np.full(len(feature_matrix), (feature_count + 1) // 2),
      ],
    ),
    constraints=LinearConstraint(constraints, values, values),
    options={"presolve": True, "time_limit": timeout},
  )
  if result.x is None:
    return None
  return [
    label for label, chosen in zip(labels, result.x[:feature_count])
    if chosen > 0.5
  ]


def _xor_span_expression(
  feature_matrix: np.ndarray,
  values: np.ndarray,
  labels: list[str],
) -> list[str] | None:
  """Return one exact GF(2) expression without optimizing its weight."""

  row_count, feature_count = feature_matrix.shape
  basis: dict[int, tuple[int, int]] = {}
  for feature in range(feature_count):
    vector = sum(
      int(feature_matrix[row, feature]) << row
      for row in range(row_count)
    )
    combination = 1 << feature
    while vector:
      pivot = vector.bit_length() - 1
      if pivot not in basis:
        basis[pivot] = (vector, combination)
        break
      old_vector, old_combination = basis[pivot]
      vector ^= old_vector
      combination ^= old_combination

  target = sum(int(value) << row for row, value in enumerate(values))
  combination = 0
  while target:
    pivot = target.bit_length() - 1
    if pivot not in basis:
      return None
    vector, update = basis[pivot]
    target ^= vector
    combination ^= update
  return [
    label for feature, label in enumerate(labels)
    if combination & (1 << feature)
  ]


def _sparse_xor_expression(
  feature_matrix: np.ndarray,
  values: np.ndarray,
  labels: list[str],
) -> list[str] | None:
  """Find an exact expression of at most four distinct GF(2) features."""

  target = sum(int(value) << row for row, value in enumerate(values))
  unique: dict[int, tuple[str, int]] = {}
  for feature, label in enumerate(labels):
    mask = sum(
      int(feature_matrix[row, feature]) << row
      for row in range(len(feature_matrix))
    )
    if mask and mask not in unique:
      unique[mask] = (label, feature)
  masks = tuple(unique)
  if target in unique:
    return [unique[target][0]]

  pairs: dict[int, tuple[int, int]] = {}
  for first, first_mask in enumerate(masks):
    for second in range(first + 1, len(masks)):
      combined = first_mask ^ masks[second]
      if combined == target:
        return [unique[first_mask][0], unique[masks[second]][0]]
      pairs.setdefault(combined, (first, second))

  mask_position = {mask: index for index, mask in enumerate(masks)}
  for combined, (first, second) in pairs.items():
    third = mask_position.get(target ^ combined)
    if third is not None and third not in (first, second):
      return [
        unique[masks[index]][0] for index in (first, second, third)
      ]
  for combined, first_pair in pairs.items():
    second_pair = pairs.get(target ^ combined)
    if second_pair is None:
      continue
    indices = set(first_pair + second_pair)
    if len(indices) == 4:
      return [unique[masks[index]][0] for index in sorted(indices)]
  return None


def _visible_quadratic_expression(
  graph: np.ndarray,
  values: np.ndarray,
  width: int,
  timeout: float,
) -> list[str] | None:
  names = (
    [f"x{bit}" for bit in reversed(range(width))]
    + [f"y{bit}" for bit in reversed(range(2 * width))]
  )
  columns = [np.ones(len(graph), dtype=np.int8)]
  labels = ["1"]
  columns.extend(graph[:, index] for index in range(graph.shape[1]))
  labels.extend(names)
  for first in range(graph.shape[1]):
    for second in range(first + 1, graph.shape[1]):
      columns.append(graph[:, first] * graph[:, second])
      labels.append(f"{names[first]}*{names[second]}")
  return _minimum_xor_expression(
    np.column_stack(columns), values, labels, timeout
  )


def _carry_atom_features(
  width: int,
) -> tuple[np.ndarray, list[str]]:
  traces = [square_column_trace(x, width) for x in range(1 << width)]
  columns = [np.ones(1 << width, dtype=np.int8)]
  labels = ["1"]
  for column in range(2 * width):
    for field in ("diagonal", "cross_products", "carry_in", "total", "carry_out"):
      field_values = [getattr(trace[column], field) for trace in traces]
      maximum = max(field_values)
      for bit in range(maximum.bit_length()):
        columns.append(np.asarray([
          (value >> bit) & 1 for value in field_values
        ], dtype=np.int8))
        labels.append(f"{field}[{column}].b{bit}")
      for threshold in range(1, maximum + 1):
        columns.append(np.asarray([
          int(value >= threshold) for value in field_values
        ], dtype=np.int8))
        labels.append(f"{field}[{column}]>={threshold}")
  return np.column_stack(columns), labels


def _quadratic_features(
  originals: np.ndarray,
  names: list[str],
) -> tuple[np.ndarray, list[str]]:
  unique_columns = []
  unique_names = []
  seen = set()
  def add(column: np.ndarray, name: str) -> None:
    key = bytes(column)
    if key in seen:
      return
    seen.add(key)
    unique_columns.append(column)
    unique_names.append(name)
  for index, name in enumerate(names):
    add(originals[:, index], name)
  columns = unique_columns[:]
  labels = unique_names[:]
  for first in range(len(unique_columns)):
    for second in range(first + 1, len(unique_columns)):
      column = unique_columns[first] * unique_columns[second]
      key = bytes(column)
      if key in seen:
        continue
      seen.add(key)
      columns.append(column)
      labels.append(f"{unique_names[first]}*{unique_names[second]}")
  return np.column_stack(columns), labels


def _coordinate_record(
  width: int,
  values: list[int],
  graph: np.ndarray,
  timeout: float,
) -> dict[str, object]:
  monomials = _anf(values)
  visible = _visible_quadratic_expression(
    graph, np.asarray(values, dtype=np.int8), width, timeout
  )
  carry_features, carry_labels = _carry_atom_features(width)
  carry = _minimum_xor_expression(
    carry_features, np.asarray(values, dtype=np.int8),
    carry_labels, timeout
  )
  carry_span = _xor_span_expression(
    carry_features, np.asarray(values, dtype=np.int8), carry_labels
  )
  carry_quadratic_features, carry_quadratic_labels = _quadratic_features(
    carry_features, carry_labels
  )
  carry_quadratic = _sparse_xor_expression(
    carry_quadratic_features,
    np.asarray(values, dtype=np.int8),
    carry_quadratic_labels,
  )
  carry_quadratic_minimum = _minimum_xor_expression(
    carry_quadratic_features,
    np.asarray(values, dtype=np.int8),
    carry_quadratic_labels,
    timeout,
  )
  return {
    "support": [index for index, value in enumerate(values) if value],
    "anf_degree": max((mask.bit_count() for mask in monomials), default=0),
    "anf_terms": [_monomial(mask) for mask in monomials],
    "visible_quadratic_xor": visible,
    "carry_atom_xor": carry,
    "carry_atom_span_xor": carry_span,
    "carry_quadratic_xor_le_four": carry_quadratic,
    "carry_quadratic_minimum_xor": carry_quadratic_minimum,
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--width", type=int, default=5)
  parser.add_argument(
    "--supports-json",
    type=Path,
    help="analyze all_supports from a generated square certificate",
  )
  parser.add_argument(
    "--skip-affine",
    action="store_true",
    help="skip all nonzero affine combinations of auxiliary coordinates",
  )
  parser.add_argument("--expression-timeout", type=float, default=30)
  parser.add_argument("--synthesize", action="store_true")
  parser.add_argument("--qubo-timeout", type=float, default=300)
  parser.add_argument("--minimize-l1", action="store_true")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  if args.supports_json is None:
    try:
      supports = KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS[args.width]
    except KeyError as error:
      raise ValueError(
        "no known codebook at this width; pass --supports-json"
      ) from error
  else:
    certificate = json.loads(
      args.supports_json.read_text(encoding="utf-8")
    )
    certificate_width = int(
      certificate.get("target_width", certificate.get("width", args.width))
    )
    if args.width != certificate_width:
      raise ValueError(
        f"--width {args.width} disagrees with certificate width "
        f"{certificate_width}"
      )
    supports = tuple(
      tuple(map(int, support)) for support in certificate["all_supports"]
    )
  coordinate_values = [
    [int(x in support) for x in range(1 << args.width)]
    for support in map(frozenset, supports)
  ]
  graph = np.asarray([
    binary_square_semantic_bits(x, args.width)
    for x in range(1 << args.width)
  ], dtype=np.int8)
  coordinates = [
    _coordinate_record(
      args.width, values, graph, args.expression_timeout
    )
    for values in coordinate_values
  ]
  affine_coordinates = {}
  if not args.skip_affine:
    for linear_mask in range(1, 1 << len(coordinate_values)):
      for constant in (0, 1):
        values = [
          constant ^ sum(
            coordinate_values[bit][x]
            for bit in range(len(coordinate_values))
            if linear_mask & (1 << bit)
          ) % 2
          for x in range(1 << args.width)
        ]
        affine_coordinates[f"{linear_mask:b}+{constant}"] = (
          _coordinate_record(
            args.width, values, graph, args.expression_timeout
          )
        )

  payload: dict[str, object] = {
    "width": args.width,
    "semantic_variables": 3 * args.width,
    "auxiliary_variables": len(supports),
    "coordinates": coordinates,
    "affine_coordinates": affine_coordinates,
  }
  if args.width == 4:
    payload["width_independent_coordinate"] = "a0 = 1 iff x mod 8 == 5"

  if args.synthesize:
    result = synthesize_fixed_witness_qubo(
      binary_square_relation_table(args.width),
      3 * args.width,
      binary_square_auxiliary_columns(args.width, supports),
      time_limit=args.qubo_timeout,
      minimize_l1=args.minimize_l1,
      eager_constraints=True,
    )
    payload["qubo"] = asdict(result)
    if result.coefficients is not None:
      payload["qubo_metrics"] = {
        "variables": 3 * args.width + len(supports),
        "nonzero_coefficients": sum(
          coefficient != 0 for coefficient in result.coefficients
        ),
        "maximum_absolute_coefficient": max(
          map(abs, result.coefficients), default=0
        ),
      }

  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
    print(args.output)


if __name__ == "__main__":
  main()
