#!/usr/bin/env python3
"""Scan every affine shell of the compact 256 -> 512 Hensel state.

The 18-variable modulus-256 leaf has one zero word ``z`` per odd residue.
Appending two left top bits ``u,v`` and one right top bit ``w`` reduces the
new inverse condition to

    u xor v xor w = carry(z) xor affine(z).

Setting ``u=w`` leaves one exposed state bit ``v=t(z)``.  Congruently lifting
any old radix weight by 256 changes ``t`` by the corresponding coordinate,
so there are only 2^rank distinct shells rather than 2^18 lift masks.

For each shell this script asks the exact continuous necessary question:
does a quadratic function E(z,v) vanish at v=t(z) and have margin at least
one at v!=t(z), on the complete parent zero chart?  Infeasibility rejects
that shell for the equality-pair compact Hensel architecture.  Feasibility
is only a candidate: the transition must still coexist with a globally
nonnegative max-Q=2 parent separator.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_array

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.audit_dyadic512_matched_pair_lifts import (
  CATALOG,
  inherited_rows,
)


def state_features(row: tuple[int, ...], state: int) -> np.ndarray:
  bits = (*row, int(state))
  return np.asarray((
    *bits,
    *(bits[first] * bits[second]
      for first in range(len(bits))
      for second in range(first + 1, len(bits))),
    1,
  ), dtype=float)


def affine_shell_representatives(rows) -> dict[int, int]:
  """Map each parity column mask to one source-coordinate subset mask."""
  span = {0: 0}
  for coordinate in range(len(rows[0])):
    column = sum(row[coordinate] << index for index, row in enumerate(rows))
    for parity, representative in tuple(span.items()):
      span.setdefault(
        parity ^ column, representative ^ (1 << coordinate)
      )
  return span


def certificate_rows(path: Path):
  payload = json.loads(path.read_text(encoding="utf-8"))
  modulus = int(payload["modulus"])
  left = tuple(map(int, payload["left_basis"]))
  right = tuple(map(int, payload["right_basis"]))
  rows = tuple(tuple(map(int, row)) for row in payload["zero_rows"])
  carries = []
  for row in rows:
    left_sum = sum(weight * bit for weight, bit in zip(left, row))
    right_sum = sum(
      weight * bit for weight, bit in zip(right, row[len(left):])
    )
    if (left_sum * right_sum - 1) % modulus:
      raise ValueError("parent certificate contains a non-inverse zero row")
    carries.append(((left_sum * right_sum - 1) // modulus) & 1)
  if len(rows) != modulus // 2:
    raise ValueError("parent certificate is not a bijective unit chart")
  return modulus, rows, tuple(carries)


def gauged_catalog_rows(
    source_modulus: int, unit_scale: int, complement_mask: int,
):
  entries = json.loads(CATALOG.read_text(encoding="utf-8"))["entries"]
  entry = next(
    row for row in entries
    if int(row["modulus"]) == source_modulus and int(row["target"]) == 1
  )
  scale = unit_scale % source_modulus
  if scale == 0 or scale % 2 == 0:
    raise ValueError("dyadic unit scale must be odd")
  inverse_scale = pow(scale, -1, source_modulus)
  old_left = tuple(map(int, entry["left_basis"]))
  old_right = tuple(map(int, entry["right_basis"]))
  old_basis = (*old_left, *old_right)
  variables = len(old_basis)
  fixed = (0, len(old_left))
  free = tuple(index for index in range(variables) if index not in fixed)
  if not 0 <= complement_mask < (1 << len(free)):
    raise ValueError("complement mask is outside the nonfixed coordinates")
  flips = [0] * variables
  for bit, coordinate in enumerate(free):
    flips[coordinate] = (complement_mask >> bit) & 1

  # Certify that the Boolean complement gauge preserves max-Q=2.
  coefficients = tuple(map(int, entry["coefficients"]))
  linear = coefficients[:variables]
  pairs = [[0] * variables for _ in range(variables)]
  position = variables
  for first in range(variables):
    for second in range(first + 1, variables):
      pairs[first][second] = pairs[second][first] = coefficients[position]
      position += 1
  constant = coefficients[position]
  transformed_constant = (
    constant
    + sum(linear[index] * flips[index] for index in range(variables))
    + sum(
      pairs[first][second] * flips[first] * flips[second]
      for first in range(variables)
      for second in range(first + 1, variables)
    )
  )
  transformed_linear = tuple(
    (1 - 2 * flips[index]) * (
      linear[index]
      + sum(
        pairs[index][other] * flips[other]
        for other in range(variables) if other != index
      )
    )
    for index in range(variables)
  )
  if max(
      abs(transformed_constant),
      *map(abs, transformed_linear),
      *(abs(pairs[first][second])
        for first in range(variables)
        for second in range(first + 1, variables)),
  ) > 2:
    raise ValueError("complement gauge does not preserve max-Q=2")

  def complement_basis(basis, offset):
    adjusted = [
      (weight if not flips[offset + index] else -weight) % source_modulus
      for index, weight in enumerate(basis)
    ]
    adjusted[0] = (
      basis[0]
      + sum(
        basis[index] for index in range(1, len(basis))
        if flips[offset + index]
      )
    ) % source_modulus
    if any(weight == 0 for weight in adjusted):
      raise ValueError("complement gauge produced a zero radix weight")
    return tuple(adjusted)

  complemented_left = complement_basis(old_left, 0)
  complemented_right = complement_basis(old_right, len(old_left))
  left = tuple(
    scale * weight % source_modulus for weight in complemented_left
  )
  right = tuple(
    inverse_scale * weight % source_modulus for weight in complemented_right
  )
  rows = []
  carries = []
  for left_word, right_word, _auxiliary in entry["zero_minterms"]:
    old_row = (
      tuple((int(left_word) >> index) & 1 for index in range(len(left)))
      + tuple((int(right_word) >> index) & 1 for index in range(len(right)))
    )
    row = tuple(
      bit ^ flips[index] for index, bit in enumerate(old_row)
    )
    left_sum = sum(weight * bit for weight, bit in zip(left, row))
    right_sum = sum(
      weight * bit for weight, bit in zip(right, row[len(left):])
    )
    if (left_sum * right_sum - 1) % source_modulus:
      raise ValueError("paired unit scaling broke the parent inverse chart")
    rows.append(row)
    carries.append(((left_sum * right_sum - 1) // source_modulus) & 1)
  return tuple(rows), tuple(carries)


def scan(
    *, shard_index: int, shard_count: int, coefficient_bound: int | None,
    source_modulus: int = 256, parent_certificate: Path | None = None,
    unit_scale: int = 1, complement_mask: int = 0,
) -> dict:
  if parent_certificate is None:
    if unit_scale % source_modulus == 1 and complement_mask == 0:
      rows, carries = inherited_rows(source_modulus)
    else:
      rows, carries = gauged_catalog_rows(
        source_modulus, unit_scale, complement_mask,
      )
  else:
    source_modulus, rows, carries = certificate_rows(parent_certificate)
  representatives = affine_shell_representatives(rows)
  shells = tuple(sorted(representatives))
  base = sum(value << index for index, value in enumerate(carries))
  full_mask = (1 << len(rows)) - 1
  # Complementing the exposed state is a legitimate choice of the equality
  # pair orientation, so scan both affine constants explicitly.
  charts = tuple(
    (constant, shell, base ^ shell ^ (full_mask if constant else 0))
    for constant in (0, 1)
    for shell in shells
  )
  charts = charts[shard_index::shard_count]
  features = np.asarray([
    (state_features(row, 0), state_features(row, 1)) for row in rows
  ])
  variables = features.shape[-1]
  bounds = (
    [(None, None)] * variables
    if coefficient_bound is None
    else [(-coefficient_bound, coefficient_bound)] * variables
  )
  feasible = []
  status_counts: dict[str, int] = {}
  started = time.perf_counter()
  for constant, shell, target in charts:
    desired = np.fromiter(
      ((target >> index) & 1 for index in range(len(rows))),
      dtype=np.int8, count=len(rows),
    )
    valid = features[np.arange(len(rows)), desired]
    invalid = features[np.arange(len(rows)), 1 - desired]
    result = linprog(
      np.zeros(variables),
      A_ub=-csr_array(invalid),
      b_ub=-np.ones(len(rows)),
      A_eq=csr_array(valid),
      b_eq=np.zeros(len(rows)),
      bounds=bounds,
      method="highs",
    )
    status = (
      "feasible" if result.success
      else "infeasible" if result.status == 2
      else "unknown"
    )
    status_counts[status] = status_counts.get(status, 0) + 1
    if result.success:
      feasible.append({
        "affine_constant": constant,
        "shell_mask": int(shell),
        "lift_coordinate_mask": int(representatives[shell]),
        "lift_indices": [
          index for index in range(len(rows[0]))
          if representatives[shell] & (1 << index)
        ],
        "target_mask": int(target),
        "maximum_abs_coefficient": float(np.max(np.abs(result.x))),
        "nonzero_coefficients": int(np.count_nonzero(np.abs(result.x) > 1e-8)),
        "coefficients": [float(value) for value in result.x],
      })
  return {
    "format": "cryptoqubo.dyadic512-hensel-state-shell-scan.v1",
    "scope": (
      "exact continuous state-graph test on the complete verified "
      "modulus-256 zero chart; necessary, not globally sufficient"
    ),
    "source_modulus": source_modulus,
    "target_modulus": 2 * source_modulus,
    "unit_scale": unit_scale % source_modulus,
    "complement_mask": complement_mask,
    "parent_certificate": (
      str(parent_certificate) if parent_certificate is not None else None
    ),
    "parent_variables": len(rows[0]),
    "parent_zero_rows": len(rows),
    "affine_shell_rank": (len(shells) - 1).bit_length(),
    "affine_shells": len(shells),
    "affine_constants": 2,
    "total_charts": 2 * len(shells),
    "shard_index": shard_index,
    "shard_count": shard_count,
    "charts_tested": len(charts),
    "coefficient_bound": coefficient_bound,
    "status_counts": status_counts,
    "feasible": feasible,
    "elapsed_seconds": time.perf_counter() - started,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--source-modulus", type=int, default=256)
  parser.add_argument("--parent-certificate", type=Path)
  parser.add_argument("--unit-scale", type=int, default=1)
  parser.add_argument("--complement-mask", type=int, default=0)
  parser.add_argument(
    "--coefficient-bound", type=int,
    help="omit for the unbounded continuous necessary test",
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shard_count:
    parser.error("require 0 <= shard-index < shard-count")
  payload = scan(
    shard_index=args.shard_index,
    shard_count=args.shard_count,
    coefficient_bound=args.coefficient_bound,
    source_modulus=args.source_modulus,
    parent_certificate=args.parent_certificate,
    unit_scale=args.unit_scale,
    complement_mask=args.complement_mask,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    key: payload[key] for key in (
      "charts_tested", "coefficient_bound", "status_counts",
      "elapsed_seconds",
    )
  }))


if __name__ == "__main__":
  main()
