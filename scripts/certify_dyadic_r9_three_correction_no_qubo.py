#!/usr/bin/env python3
"""Extract an exact rational no-QUBO certificate for the r=9 XOR merge."""

from __future__ import annotations

import itertools
import json
from pathlib import Path
import sys

import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_dyadic_r9_three_correction_tile import (
  correction_outputs,
  features,
)


def main() -> None:
  rows = tuple(itertools.product((0, 1), repeat=8))
  valid_rows = tuple(
    row for row in rows if row[5:] == correction_outputs(row[:5])
  )
  invalid_rows = tuple(row for row in rows if row not in set(valid_rows))
  valid_features = sp.Matrix([features(row) for row in valid_rows])
  valid_rank = valid_features.rank()

  # If f_bad is in the row span of F_good, every quadratic coefficient
  # vector annihilating all good rows also annihilates this bad row.
  transposed = valid_features.T
  for invalid in invalid_rows:
    bad = sp.Matrix(features(invalid))
    if transposed.row_join(bad).rank() != valid_rank:
      continue
    solution = sp.linsolve((transposed, bad))
    vector = next(iter(solution))
    free = sorted(
      set().union(*(value.free_symbols for value in vector)),
      key=str,
    )
    substitutions = {symbol: 0 for symbol in free}
    weights = tuple(sp.factor(value.subs(substitutions)) for value in vector)
    if transposed * sp.Matrix(weights) != bad:
      raise AssertionError("rational span witness failed exact verification")
    nonzero = tuple(
      (index, str(weight))
      for index, weight in enumerate(weights) if weight
    )
    payload = {
      "status": "exact-quadratic-no-go",
      "valid_rows": len(valid_rows),
      "valid_feature_rank": valid_rank,
      "invalid_row": list(invalid),
      "invalid_expected_outputs": list(correction_outputs(invalid[:5])),
      "nonzero_valid_row_combination": [
        {
          "valid_row_index": index,
          "valid_row": list(valid_rows[index]),
          "weight": weight,
        }
        for index, weight in nonzero
      ],
      "combination_weight_sum": str(sum(weights)),
      "certificate": (
        "the invalid quadratic feature vector equals the displayed rational "
        "linear combination of valid feature vectors"
      ),
    }
    output = Path(
      "research_results/fixed_modular_qubo/"
      "power_two_expanded_frontier_20260806/"
      "r9-three-correction-exact-no-qubo.json"
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(payload, indent=2))
    return
  raise SystemExit("no single invalid feature row lies in the valid row span")


if __name__ == "__main__":
  main()
