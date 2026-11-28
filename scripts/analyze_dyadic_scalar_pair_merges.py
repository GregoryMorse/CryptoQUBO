#!/usr/bin/env python3
"""Enumerate Boolean merges of every closure-correct dyadic state pair.

For each r=10 two-state cut, all sixteen Boolean functions of the removed
states are tested as one replacement radix coordinate.  Decoder feasibility
is exact over Z/1024.  Every feasible replacement is then tested for a
globally nonnegative zero-hidden quadratic graph over all surviving DAG
coordinates by a complete continuous LP.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys

import numpy as np
from scipy import sparse
from scipy.optimize import linprog


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import qubo_features  # noqa: E402
from scripts.derive_dyadic_compact_state_lift import (  # noqa: E402
  solve_modular_affine_weights,
)
from scripts.derive_dyadic_quadratic_gate_lift import Signal, verify  # noqa: E402
from scripts.search_dyadic_quotient_module_cells import _compile_case  # noqa: E402


def _column(first: int, second: int, code: int, rows: int) -> int:
  result = 0
  for row in range(rows):
    pattern = ((first >> row) & 1) | (((second >> row) & 1) << 1)
    result |= ((code >> pattern) & 1) << row
  return result


def _quadratic_graph_status(survivors, column: int, rows: int) -> str:
  input_count = len(survivors)
  variable_count = input_count + 1
  cube = np.arange(1 << variable_count, dtype=np.uint32)
  bits = ((cube[:, None] >> np.arange(
    variable_count - 1, -1, -1, dtype=np.uint32,
  )) & 1).astype(np.int8)
  columns = [np.ones(len(bits), dtype=np.int8)]
  columns.extend(bits[:, index] for index in range(variable_count))
  columns.extend(
    bits[:, first] * bits[:, second]
    for first in range(variable_count)
    for second in range(first + 1, variable_count)
  )
  features = sparse.csr_matrix(np.column_stack(columns), dtype=float)
  inequalities = [-features]
  bounds = [np.zeros(len(bits))]
  equalities = []
  for row in range(rows):
    pattern = tuple((signal.column >> row) & 1 for signal in survivors)
    label = (column >> row) & 1
    equalities.append(qubo_features((*pattern, label)))
    inequalities.append(sparse.csr_matrix([
      -np.asarray(qubo_features((*pattern, 1 - label)), dtype=float)
    ]))
    bounds.append(np.asarray([-1.0]))
  result = linprog(
    np.zeros(features.shape[1]),
    A_ub=sparse.vstack(inequalities), b_ub=np.concatenate(bounds),
    A_eq=sparse.csr_matrix(np.asarray(equalities, dtype=float)),
    b_eq=np.zeros(rows), bounds=[(None, None)] * features.shape[1],
    method="highs",
  )
  if result.status == 0:
    return "feasible"
  if result.status == 2:
    return "infeasible"
  return "unknown"


def analyze(exponent: int) -> dict:
  rows = 1 << (exponent - 1)
  cuts = []
  for removal_index in range(15):
    source, survivors, removed, _quotient, _syndrome, _full = _compile_case(
      exponent, 2, removal_index,
    )
    first, second = (source[index].column for index in removed)
    replacements = []
    for code in range(16):
      column = _column(first, second, code, rows)
      solution = solve_modular_affine_weights(
        exponent, [*survivors, Signal("merge", column, 0, "pair_merge")],
      )
      if solution is None:
        continue
      offset, weights = solution
      updated = [
        Signal(signal.name, signal.column, weight, signal.kind,
               signal.inputs, signal.phases)
        for signal, weight in zip(
          [*survivors, Signal("merge", column, 0, "pair_merge")], weights,
        )
      ]
      verify(exponent, offset, updated)
      replacements.append({
        "truth_code": code, "state_column": column,
        "offset": offset, "decoder_weights": list(weights),
        "total_radix_variables": 2 * (exponent - 1)
        + sum(signal.kind != "input" for signal in updated),
        "quadratic_graph_status": _quadratic_graph_status(
          survivors, column, rows,
        ),
      })
    cuts.append({
      "removal_index": removal_index, "removed_indices": list(removed),
      "removed_names": [source[index].name for index in removed],
      "replacement_count": len(replacements), "replacements": replacements,
    })
  return {
    "format": "cryptoqubo.dyadic-scalar-pair-merges.v1",
    "exponent": exponent, "cuts": cuts,
    "decoder_feasible_cuts": sum(bool(cut["replacements"]) for cut in cuts),
    "quadratic_feasible_replacements": sum(
      replacement["quadratic_graph_status"] == "feasible"
      for cut in cuts for replacement in cut["replacements"]
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--exponent", type=int, default=10)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = analyze(args.exponent)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "decoder_feasible_cuts", "quadratic_feasible_replacements",
  )}))


if __name__ == "__main__":
  main()
