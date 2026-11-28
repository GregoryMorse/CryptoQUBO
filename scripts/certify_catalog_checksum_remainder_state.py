#!/usr/bin/env python3
"""Certify a catalog leaf plus exposed parity-checksum remainder state.

For every original assignment ``x`` this exposes the deterministic state

    sum(x) = 2 * binary_value(t) + s,

where ``s`` is one remainder bit.  The catalog zero witnesses are lifted to
that graph and a complete LP (not a sampled CEGAR relaxation) maximizes the
invalid margin with every QUBO coefficient bounded by one.  With
``--full-cube``, all settings of the added variables are constrained, giving
strict existential QUBO semantics rather than only an arithmetic-graph test.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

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


def word_bits(word: int, width: int) -> tuple[int, ...]:
  return tuple((int(word) >> bit) & 1 for bit in range(width))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument(
    "--full-cube", action="store_true",
    help="exhaust every assignment of original and added variables",
  )
  parser.add_argument(
    "--omit-quotient", action="store_true",
    help="append only the parity remainder state, not quotient bits",
  )
  parser.add_argument(
    "--exact-denominator", type=int,
    help="round normalized coefficients at this scale and verify exactly",
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  entry = load_modular_cache(args.cache)[
    (args.modulus, args.target, False)
  ]
  if entry[7]:
    raise ValueError("the catalog leaf must have zero auxiliaries")
  left_width, right_width = map(int, entry[:2])
  original_count = left_width + right_width
  quotient_width = (
    0 if args.omit_quotient
    else max(1, (original_count // 2).bit_length())
  )

  def augment(row):
    total = sum(row)
    quotient, remainder = divmod(total, 2)
    return tuple(row) + tuple(
      (quotient >> bit) & 1 for bit in range(quotient_width)
    ) + (remainder,)

  selected_original = [
    word_bits(left_word, left_width) + word_bits(right_word, right_width)
    for left_word, right_word, auxiliary_word in entry[5]
    if not auxiliary_word
  ]
  selected = np.asarray(
    [augment(row) for row in selected_original], dtype=np.int8
  )
  original = np.asarray([
    word_bits(word, original_count)
    for word in range(1 << original_count)
  ], dtype=np.int8)
  graph = np.asarray([augment(row) for row in original], dtype=np.int8)
  left_basis = np.asarray(entry[2], dtype=np.int64)
  right_basis = np.asarray(entry[3], dtype=np.int64)
  left_values = original[:, :left_width] @ left_basis
  right_values = original[:, left_width:] @ right_basis
  valid = (
    (left_values * right_values) % args.modulus == args.target
  )

  if args.full_cube:
    evaluation_rows = np.asarray([
      word_bits(word, graph.shape[1])
      for word in range(1 << graph.shape[1])
    ], dtype=np.int8)
    evaluation_original = evaluation_rows[:, :original_count]
    left_values = evaluation_original[:, :left_width] @ left_basis
    right_values = evaluation_original[:, left_width:] @ right_basis
    valid = (
      (left_values * right_values) % args.modulus == args.target
    )
  else:
    evaluation_rows = graph

  graph_features = csr_array(feature_matrix(evaluation_rows), dtype=float)
  selected_features = csr_array(feature_matrix(selected), dtype=float)
  coefficient_count = graph_features.shape[1]
  objective = np.zeros(coefficient_count + 1)
  objective[-1] = -1.0
  inequalities = hstack([
    -graph_features,
    csr_array((~valid).astype(float)[:, None]),
  ], format="csr")
  equalities = hstack([
    selected_features,
    csr_array((len(selected), 1)),
  ], format="csr")
  lp = linprog(
    objective,
    A_ub=inequalities,
    b_ub=np.zeros(len(evaluation_rows)),
    A_eq=equalities,
    b_eq=np.zeros(len(selected)),
    bounds=[(-1.0, 1.0)] * coefficient_count + [(0.0, None)],
    method="highs",
    options={
      "dual_feasibility_tolerance": 1e-9,
      "primal_feasibility_tolerance": 1e-9,
    },
  )
  result = {
    "format": "cryptoqubo.catalog-checksum-remainder-quality.v1",
    "modulus": args.modulus,
    "target": args.target,
    "left_basis": list(map(int, entry[2])),
    "right_basis": list(map(int, entry[3])),
    "original_variables": original_count,
    "quotient_variables": quotient_width,
    "quotient_omitted": args.omit_quotient,
    "remainder_variables": 1,
    "total_variables": int(graph.shape[1]),
    "verification_domain": "full_cube" if args.full_cube else "checksum_graph",
    "rows_exhausted": len(evaluation_rows),
    "selected_zero_witnesses": len(selected),
    "lp_success": bool(lp.success),
    "lp_status": int(lp.status),
    "lp_message": lp.message,
  }
  if lp.success:
    coefficients = lp.x[:coefficient_count]
    energies = graph_features @ coefficients
    margin = float(lp.x[-1])
    result.update({
      "normalized_margin": margin,
      "unit_margin_max_abs_coefficient": float(1.0 / margin),
      "nonzero_coefficients": int(
        np.count_nonzero(np.abs(coefficients) > 1e-8)
      ),
      "coefficient_count": coefficient_count,
      "minimum_valid_energy": float(np.min(energies[valid])),
      "minimum_invalid_energy": float(np.min(energies[~valid])),
      "selected_max_abs_energy": float(
        np.max(np.abs(selected_features @ coefficients))
      ),
      "normalized_coefficients": coefficients.tolist(),
    })
    if args.exact_denominator:
      integer_coefficients = np.rint(
        coefficients * args.exact_denominator
      ).astype(np.int64)
      reconstruction_error = float(np.max(np.abs(
        coefficients
        - integer_coefficients.astype(float) / args.exact_denominator
      )))
      integer_energies = np.asarray(
        graph_features @ integer_coefficients
      ).reshape(-1).astype(np.int64)
      selected_integer_energies = np.asarray(
        selected_features @ integer_coefficients
      ).reshape(-1).astype(np.int64)
      exact_verified = bool(
        reconstruction_error <= 1e-9
        and np.min(integer_energies[valid]) >= 0
        and np.min(integer_energies[~valid]) >= 1
        and np.max(np.abs(selected_integer_energies)) == 0
      )
      result["integer_exactification"] = {
        "verified": exact_verified,
        "denominator": args.exact_denominator,
        "maximum_reconstruction_error": reconstruction_error,
        "max_abs_coefficient": int(np.max(np.abs(integer_coefficients))),
        "nonzero_coefficients": int(np.count_nonzero(integer_coefficients)),
        "minimum_valid_energy": int(np.min(integer_energies[valid])),
        "minimum_invalid_energy": int(np.min(integer_energies[~valid])),
        "selected_max_abs_energy": int(
          np.max(np.abs(selected_integer_energies))
        ),
        "coefficients": integer_coefficients.tolist(),
      }
  rendered = json.dumps(result, indent=2)
  print(rendered)
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered + "\n", encoding="utf-8")


if __name__ == "__main__":
  main()
