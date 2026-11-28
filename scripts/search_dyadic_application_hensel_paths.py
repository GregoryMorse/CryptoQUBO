#!/usr/bin/env python3
"""Exact two-cell Hensel paths over the complete relation-cell applications.

This strictly extends ``search_dyadic_singleton_hensel_paths.py``.  A Hensel
step may expose both outputs of any catalogued 3-input/2-output relation cell.
The first step is exhausted globally.  For a two-state first step, the second
step is restricted only by the total-state cap and is found through an exact
inverted application index; for a one-state first step all applications remain
eligible.  No Hamming or residual heuristic selects the paths.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient  # noqa: E402
from sat_qubo.relation_cell_catalog import unbounded_vector_relation_cells  # noqa: E402
from scripts.derive_dyadic_compact_state_lift import (  # noqa: E402
  solve_modular_affine_weights,
)
from scripts.derive_dyadic_quadratic_gate_lift import Signal, verify  # noqa: E402
from scripts.search_dyadic_quotient_module_cells import (  # noqa: E402
  CellApplication, _compile_case, _extension_solution,
  _generate_applications, _span,
)
from scripts.search_dyadic_relation_cell_beam import (  # noqa: E402
  _compose, _functional_quotient,
)


def _matrix_columns(quotient) -> tuple[int, ...]:
  return tuple(
    sum((row[column] & 1) << row_index
        for row_index, row in enumerate(quotient.matrix))
    for column in range(len(quotient.matrix[0]))
  )


def _parity_signature(quotient, columns: tuple[int, ...], value: int) -> int:
  """Packed full-row quotient signature of a Boolean truth column mod two."""
  pivot_values = tuple((value >> row) & 1 for row in quotient.pivot_rows)
  weights = tuple(
    sum((entry & 1) * bit for entry, bit in zip(row, pivot_values)) & 1
    for row in quotient.inverse_pivot_matrix
  )
  residual = value
  for column, weight in zip(columns, weights):
    if weight:
      residual ^= column
  if any((residual >> row) & 1 for row in quotient.pivot_rows):
    raise AssertionError("parity quotient failed to clear a pivot row")
  return residual


def _target_obstruction(quotient, target: tuple[int, ...]) -> tuple[int, int]:
  syndrome = quotient.syndrome(target)
  exponent = quotient.modulus.bit_length() - 1
  represented = min(
    ((value & -value).bit_length() - 1 for value in syndrome if value),
    default=exponent,
  )
  obstruction = sum(
    ((value >> represented) & 1) << row
    for row, value in zip(quotient.free_rows, syndrome)
  ) if represented < exponent else 0
  return represented, obstruction


def _application_span(
    application: CellApplication,
    signatures: dict[int, int],
    existing: frozenset[int] = frozenset(),
) -> tuple[int, ...]:
  return _span(tuple(
    signatures[column] for column in application.novel
    if column not in existing
  ))


def search(
    exponent: int,
    removal_count: int,
    removal_index: int,
    maximum_novel: int,
    library_size: int,
    maximum_roots: int,
    timeout: float,
) -> dict:
  started = time.monotonic()
  source, survivors, removed, base, target_syndrome, full = _compile_case(
    exponent, removal_count, removal_index,
  )
  rows = 1 << (exponent - 1)
  target = tuple(pow(1 + 2 * row, -1, 1 << exponent)
                 for row in range(rows))
  all_cells = _functional_quotient(unbounded_vector_relation_cells())
  cells = all_cells[:library_size] if library_size else all_cells
  applications = _generate_applications(survivors, rows, full, cells)
  cells_by_code = {cell.code: cell for cell in all_cells}
  by_column: dict[int, list[int]] = {}
  singleton_indices = []
  for index, application in enumerate(applications):
    if len(application.novel) == 1:
      singleton_indices.append(index)
    for column in application.novel:
      by_column.setdefault(column, []).append(index)

  base_columns = _matrix_columns(base)
  candidate_columns = tuple(sorted(by_column))
  base_signatures = {
    column: _parity_signature(base, base_columns, column)
    for column in candidate_columns
  }
  base_bits, base_obstruction = _target_obstruction(base, target)
  roots = []
  exact_tests = 0
  best_bits = base_bits
  best = None
  hit = None
  timed_out = False

  def finish(indices: tuple[int, ...], novel: tuple[int, ...], lift: int) -> None:
    nonlocal hit
    trial = [*survivors, *(
      Signal(f"application_state_{number}", column, 0,
             "relation_cell_output")
      for number, column in enumerate(novel)
    )]
    solved = solve_modular_affine_weights(exponent, trial)
    if solved is None:
      raise AssertionError("quotient path failed independent decoder solve")
    offset, weights = solved
    updated = [
      Signal(signal.name, signal.column, weight, signal.kind,
             signal.inputs, signal.phases)
      for signal, weight in zip(trial, weights)
    ]
    verify(exponent, offset, updated)
    steps = tuple(applications[index].step for index in indices)
    state = type("State", (), {"novel": novel, "steps": steps})()
    hit = {
      "application_indices": list(indices),
      "removed_indices": list(removed),
      "removed_names": [source[index].name for index in removed],
      "novel_columns": list(novel),
      "steps": [asdict(step) for step in steps],
      "offset": offset,
      "signals": [asdict(signal) for signal in updated],
      "combined_cell_qubo": _compose(
        state, survivors, cells_by_code, rows,
      ),
      "represented_bits": lift,
      "radix_variables": 2 * (exponent - 1)
      + sum(signal.kind != "input" for signal in updated),
    }

  for index, application in enumerate(applications):
    if base_obstruction not in _application_span(
        application, base_signatures,
    ):
      continue
    exact_tests += 1
    lift, weights = _extension_solution(
      base, target_syndrome, application.novel,
    )
    if lift > best_bits:
      best_bits = lift
      best = {"applications": [index], "novel": list(application.novel)}
    if weights is not None:
      finish((index,), application.novel, lift)
      break
    roots.append((lift, index))
  roots.sort(key=lambda item: (-item[0], len(applications[item[1]].novel),
                               item[1]))
  if maximum_roots:
    roots = roots[:maximum_roots]

  second_candidates = 0
  for _root_lift, root_index in roots:
    if hit is not None:
      break
    if timeout and time.monotonic() - started >= timeout:
      timed_out = True
      break
    root = applications[root_index]
    existing = frozenset(root.novel)
    extended_matrix = tuple(
      (*row, *((column >> row_index) & 1 for column in root.novel))
      for row_index, row in enumerate(base.matrix)
    )
    try:
      quotient = compile_full_rank_power_two_quotient(
        extended_matrix, base.modulus,
      )
    except ValueError:
      continue
    represented, obstruction = _target_obstruction(quotient, target)
    if represented == exponent:
      continue
    quotient_columns = _matrix_columns(quotient)

    if len(root.novel) == 1:
      eligible = range(len(applications))
    else:
      eligible_set = set(singleton_indices)
      for column in root.novel:
        eligible_set.update(by_column[column])
      eligible = sorted(eligible_set)
    needed_columns = sorted({
      column
      for index in eligible
      for column in applications[index].novel
      if column not in existing
    })
    signatures = {
      column: _parity_signature(quotient, quotient_columns, column)
      for column in needed_columns
    }
    for second_index in eligible:
      if second_index == root_index:
        continue
      second = applications[second_index]
      union = tuple(sorted(existing | set(second.novel)))
      if len(union) > maximum_novel:
        continue
      if obstruction not in _application_span(second, signatures, existing):
        continue
      second_candidates += 1
      exact_tests += 1
      lift, weights = _extension_solution(base, target_syndrome, union)
      if lift > best_bits:
        best_bits = lift
        best = {
          "applications": [root_index, second_index],
          "novel": list(union),
        }
      if weights is not None:
        finish((root_index, second_index), union, lift)
        break
    if hit is not None:
      break

  status = "sat" if hit is not None else (
    "timeout" if timed_out else (
      "bounded" if maximum_roots and len(roots) == maximum_roots
      else "exhausted"
    )
  )
  return {
    "format": "cryptoqubo.dyadic-application-hensel-paths.v1",
    "status": status,
    "verified": hit is not None,
    "scope": (
      "one or two complete direct 3-input/2-output relation-cell "
      "applications, exact high-valuation quotient joins"
    ),
    "exponent": exponent,
    "removal_count": removal_count,
    "removal_index": removal_index,
    "removed_indices": list(removed),
    "maximum_novel": maximum_novel,
    "available_relation_cells": len(all_cells),
    "used_relation_cells": len(cells),
    "applications": len(applications),
    "candidate_columns": len(candidate_columns),
    "singleton_applications": len(singleton_indices),
    "base_represented_bits": base_bits,
    "root_candidates": len(roots),
    "maximum_roots": maximum_roots,
    "second_candidates": second_candidates,
    "exact_module_tests": exact_tests,
    "best_represented_bits": best_bits,
    "best_candidate": best,
    "seconds": time.monotonic() - started,
    "result": hit,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--exponent", type=int, required=True)
  parser.add_argument("--removal-count", type=int, required=True)
  parser.add_argument("--removal-index", type=int, required=True)
  parser.add_argument("--maximum-novel", type=int, required=True)
  parser.add_argument("--library-size", type=int, default=0)
  parser.add_argument("--maximum-roots", type=int, default=0)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(
    args.exponent, args.removal_count, args.removal_index,
    args.maximum_novel, args.library_size, args.maximum_roots, args.timeout,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "exponent", "removal_index", "status", "verified",
    "root_candidates", "second_candidates", "exact_module_tests",
    "best_represented_bits", "seconds",
  )}))


if __name__ == "__main__":
  main()
