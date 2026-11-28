#!/usr/bin/env python3
"""Measure low bits of the true modular-product quotient as QUBO state.

For each catalog zero witness, append the requested low bits of
``q = (a*b-target)/modulus``.  Every assignment of the original and state
variables is then constrained by one complete minimax LP, so the result has
strict existential semantics rather than assuming the quotient relation.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_array, hstack

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))
SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
  sys.path.insert(0, str(SCRIPTS))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from certify_checksum_quadratic_no_go import feature_matrix


def bits(word: int, width: int) -> tuple[int, ...]:
  return tuple((int(word) >> bit) & 1 for bit in range(width))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--maximum-bits", type=int, default=4)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  entry = load_modular_cache(args.cache)[
    (args.modulus, args.target, False)
  ]
  if entry[7]:
    raise ValueError("the catalog leaf must have zero auxiliaries")
  left_width, right_width = map(int, entry[:2])
  original_count = left_width + right_width
  left_basis = np.asarray(entry[2], dtype=np.int64)
  right_basis = np.asarray(entry[3], dtype=np.int64)
  selected_original = [
    bits(left_word, left_width) + bits(right_word, right_width)
    for left_word, right_word, auxiliary_word in entry[5]
    if not auxiliary_word
  ]

  records = []
  for quotient_bits in range(1, args.maximum_bits + 1):
    def augment(row):
      left = sum(
        bit * weight for bit, weight in zip(row[:left_width], left_basis)
      )
      right = sum(
        bit * weight for bit, weight in zip(row[left_width:], right_basis)
      )
      quotient, remainder = divmod(
        left * right - args.target, args.modulus
      )
      if remainder:
        raise ValueError("catalog witness is not valid")
      return tuple(row) + bits(quotient, quotient_bits)

    selected = np.asarray(
      [augment(row) for row in selected_original], dtype=np.int8
    )
    total_variables = original_count + quotient_bits
    rows = np.asarray([
      bits(word, total_variables)
      for word in range(1 << total_variables)
    ], dtype=np.int8)
    original = rows[:, :original_count]
    left_values = original[:, :left_width] @ left_basis
    right_values = original[:, left_width:] @ right_basis
    valid = (
      (left_values * right_values) % args.modulus == args.target
    )
    features = csr_array(feature_matrix(rows), dtype=float)
    selected_features = csr_array(feature_matrix(selected), dtype=float)
    coefficient_count = features.shape[1]
    inequalities = hstack([
      -features,
      csr_array((~valid).astype(float)[:, None]),
    ], format="csr")
    equalities = hstack([
      selected_features, csr_array((len(selected), 1))
    ], format="csr")
    started = time.time()
    lp = linprog(
      np.r_[np.zeros(coefficient_count), -1.0],
      A_ub=inequalities,
      b_ub=np.zeros(len(rows)),
      A_eq=equalities,
      b_eq=np.zeros(len(selected)),
      bounds=[(-1.0, 1.0)] * coefficient_count + [(0.0, None)],
      method="highs",
    )
    record = {
      "quotient_low_bits": quotient_bits,
      "total_variables": total_variables,
      "rows_exhausted": len(rows),
      "lp_success": bool(lp.success),
      "runtime_seconds": time.time() - started,
    }
    if lp.success:
      coefficients = lp.x[:coefficient_count]
      energies = np.asarray(features @ coefficients).reshape(-1)
      margin = float(lp.x[-1])
      record.update({
        "normalized_margin": margin,
        "unit_margin_max_abs_coefficient": float(1.0 / margin),
        "nonzero_coefficients": int(
          np.count_nonzero(np.abs(coefficients) > 1e-8)
        ),
        "minimum_valid_energy": float(np.min(energies[valid])),
        "minimum_invalid_energy": float(np.min(energies[~valid])),
        "selected_max_abs_energy": float(np.max(np.abs(
          selected_features @ coefficients
        ))),
        "normalized_coefficients": coefficients.tolist(),
      })
    records.append(record)

  result = {
    "format": "cryptoqubo.catalog-intrinsic-quotient-low-bits-quality.v1",
    "modulus": args.modulus,
    "target": args.target,
    "left_basis": list(map(int, entry[2])),
    "right_basis": list(map(int, entry[3])),
    "state_definition": (
      "low bits of q=(a*b-target)/modulus on selected valid witnesses"
    ),
    "verification_domain": "full_cube",
    "results": records,
  }
  rendered = json.dumps(result, indent=2)
  print(rendered)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(rendered + "\n", encoding="utf-8")


if __name__ == "__main__":
  main()
