#!/usr/bin/env python3
"""Syndrome-guided relation-cell resynthesis of compact dyadic leaves.

The earlier beam generated Boolean state columns first and repeatedly asked
whether they happened to improve the affine decoder.  This program compiles
the surviving decoder columns into the exact quotient module

    (Z/(2**r))**rows / image(survivors).

Every candidate relation-cell output then has an additive coset signature.
At the first unresolved 2-adic bit, pairs of complete cells are joined by an
exact syndrome meet-in-the-middle rather than by Hamming distance.  Only
compatible unions reach the full modular solver.  This first implementation
is deliberately finite and auditable: both cells read only the surviving
coordinates, while their one or two exposed outputs may be shared.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
import itertools
import json
from pathlib import Path
import sys
import time
from typing import Iterable


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (  # noqa: E402
  FullRankPowerTwoQuotient,
  compile_full_rank_power_two_quotient,
  solve_power_of_two_modular_linear_system,
)
from sat_qubo.relation_cell_catalog import (  # noqa: E402
  VectorRelationCell, unbounded_vector_relation_cells,
)
from scripts.derive_dyadic_compact_state_lift import (  # noqa: E402
  solve_modular_affine_weights,
)
from scripts.derive_dyadic_quadratic_gate_lift import (  # noqa: E402
  Signal, verify,
)
from scripts.search_dyadic_majority_cut_rewrites import (  # noqa: E402
  _build_verified_source, _closure_correct_removals,
)
from scripts.search_dyadic_relation_cell_beam import (  # noqa: E402
  Step, _cell_score, _compose, _functional_quotient, _physical,
  _truth_column_fast,
)
from scripts.search_dyadic_vector_cell_windows import (  # noqa: E402
  _remap_survivors, scalar_truth_code,
)


@dataclass(frozen=True)
class CellApplication:
  """One relation cell applied directly to surviving coordinates."""

  novel: tuple[int, ...]
  step: Step


def _column_values(column: int, rows: int) -> tuple[int, ...]:
  return tuple((column >> row) & 1 for row in range(rows))


def _pack_parity(values: Iterable[int]) -> int:
  result = 0
  for index, value in enumerate(values):
    result |= (int(value) & 1) << index
  return result


def _span(values: tuple[int, ...]) -> tuple[int, ...]:
  """Return the complete GF(2) span of at most two packed syndromes."""
  return tuple(sorted({
    result
    for selected in itertools.product((0, 1), repeat=len(values))
    for result in [
      0 if not values else _xor_selected(values, selected)
    ]
  }))


def _xor_selected(values: tuple[int, ...], selected: tuple[int, ...]) -> int:
  result = 0
  for value, keep in zip(values, selected):
    if keep:
      result ^= value
  return result


def _compile_case(
    exponent: int, removal_count: int, removal_index: int,
) -> tuple[
    list[Signal], list[Signal], tuple[int, ...], FullRankPowerTwoQuotient,
    tuple[int, ...], int,
]:
  _current, _offset, source = _build_verified_source(exponent)
  removals = _closure_correct_removals(source, removal_count)
  if not 0 <= removal_index < len(removals):
    raise ValueError("removal index outside closure-correct removal list")
  removed = removals[removal_index]
  survivors, _indices = _remap_survivors(source, removed)
  rows = 1 << (exponent - 1)
  full = (1 << rows) - 1
  columns = (full, *(signal.column for signal in survivors))
  matrix = tuple(
    tuple((column >> row) & 1 for column in columns)
    for row in range(rows)
  )
  quotient = compile_full_rank_power_two_quotient(matrix, 1 << exponent)
  targets = tuple(pow(1 + 2 * row, -1, 1 << exponent)
                  for row in range(rows))
  target_syndrome = quotient.syndrome(targets)
  return source, survivors, removed, quotient, target_syndrome, full


def _generate_applications(
    survivors: list[Signal], rows: int, full: int,
    cells: tuple[VectorRelationCell, ...],
) -> tuple[CellApplication, ...]:
  """Enumerate and truth-column-deduplicate all direct cell applications."""
  available = tuple(signal.column for signal in survivors)
  available_set = set(available)
  best: dict[tuple[int, ...], CellApplication] = {}
  cell_by_code = {cell.code: cell for cell in cells}
  scalar = tuple((
    cell,
    scalar_truth_code(cell.code, 0),
    scalar_truth_code(cell.code, 1),
  ) for cell in cells)
  for selected in itertools.combinations(range(len(available)), 3):
    inputs = tuple(available[index] for index in selected)
    truth_cache = tuple(
      _truth_column_fast(inputs, truth_code, full)
      for truth_code in range(256)
    )
    for cell, first_code, second_code in scalar:
      outputs = (truth_cache[first_code], truth_cache[second_code])
      physical = tuple(_physical(column, full) for column in outputs)
      if any(item is None for item in physical):
        continue
      novel = tuple(sorted({
        item[0] for item in physical if item[0] not in available_set
      }))
      if not novel or len(novel) > 2:
        continue
      application = CellApplication(novel, Step(cell.code, inputs, outputs))
      incumbent = best.get(novel)
      if incumbent is None or _cell_score(cell) < _cell_score(
          cell_by_code[incumbent.step.code]
      ):
        best[novel] = application
  return tuple(sorted(
    best.values(),
    key=lambda item: (len(item.novel), item.novel, item.step.code),
  ))


def _extension_solution(
    quotient: FullRankPowerTwoQuotient,
    target_syndrome: tuple[int, ...],
    columns: tuple[int, ...],
) -> tuple[int, tuple[int, ...] | None]:
  """Return exact lift depth and full-modulus novel weights, if feasible."""
  signatures = tuple(
    quotient.syndrome(_column_values(column, len(quotient.matrix)))
    for column in columns
  )
  matrix = tuple(tuple(signature[row] for signature in signatures)
                 for row in range(len(target_syndrome)))
  exponent = quotient.modulus.bit_length() - 1
  try:
    extension_quotient = compile_full_rank_power_two_quotient(
      matrix, quotient.modulus,
    )
  except ValueError:
    extension_quotient = None
  if extension_quotient is not None:
    lift = extension_quotient.represented_bits(target_syndrome)
    if lift != exponent:
      return lift, None
    weights = extension_quotient.coefficients(target_syndrome)
    if any(
        sum(value * weight for value, weight in zip(row, weights))
        % quotient.modulus != target % quotient.modulus
        for row, target in zip(matrix, target_syndrome)
    ):
      raise AssertionError("compiled extension emitted invalid weights")
    return lift, weights
  low, high = 0, exponent + 1
  while high - low > 1:
    middle = (low + high) // 2
    solved = solve_power_of_two_modular_linear_system(
      matrix, target_syndrome, 1 << middle,
    )
    if solved is None:
      high = middle
    else:
      low = middle
  if low != exponent:
    return low, None
  solved = solve_power_of_two_modular_linear_system(
    matrix, target_syndrome, quotient.modulus,
  )
  if solved is None:
    raise AssertionError("binary-searched full lift disappeared")
  return low, solved.particular


def search(
    exponent: int,
    removal_count: int,
    removal_index: int,
    maximum_novel: int,
    library_size: int,
    maximum_compatible_pairs: int,
    maximum_stage_frontier: int,
    timeout: float,
) -> dict:
  started = time.monotonic()
  source, survivors, removed, quotient, target_syndrome, full = _compile_case(
    exponent, removal_count, removal_index,
  )
  rows = 1 << (exponent - 1)
  base_lift = min(
    ((value & -value).bit_length() - 1
     for value in target_syndrome if value),
    default=exponent,
  )
  if base_lift == exponent:
    raise AssertionError("removed states did not change decoder feasibility")
  obstruction = _pack_parity(value >> base_lift
                             for value in target_syndrome)

  all_cells = _functional_quotient(unbounded_vector_relation_cells())
  cells = all_cells[:library_size] if library_size else all_cells
  applications = _generate_applications(survivors, rows, full, cells)
  column_signature: dict[int, tuple[int, ...]] = {}
  column_obstruction: dict[int, int] = {}
  for application in applications:
    for column in application.novel:
      if column in column_signature:
        continue
      signature = quotient.syndrome(_column_values(column, rows))
      column_signature[column] = signature
      column_obstruction[column] = _pack_parity(signature)

  # Index the complete first-obstruction span of every application.  A pair
  # is considered only when its two spans can sum to the target syndrome.
  span_index: dict[int, list[int]] = {}
  application_spans = []
  for index, application in enumerate(applications):
    span = _span(tuple(column_obstruction[column]
                       for column in application.novel))
    application_spans.append(span)
    for value in span:
      # Zero means this cell is unused in the obstruction equation.  All
      # single-cell closures were tested separately, so indexing it here only
      # creates a quadratic flood of redundant pairs.
      if not value:
        continue
      span_index.setdefault(value, []).append(index)

  tested_unions = set()
  lift_by_union: dict[tuple[int, ...], int] = {}
  exact_tests = 0
  compatible_pairs = 0
  best_lift = base_lift
  best = None
  hit = None
  timed_out = False
  third_stage_lift = base_lift
  third_stage_trials = 0
  singleton_indices = tuple(
    index for index, application in enumerate(applications)
    if len(application.novel) == 1
  )

  def test(indices: tuple[int, ...]) -> int | None:
    nonlocal exact_tests, best_lift, best, hit
    chosen = tuple(applications[index] for index in indices)
    novel = tuple(sorted({column for item in chosen for column in item.novel}))
    if len(novel) > maximum_novel or novel in tested_unions:
      return lift_by_union.get(novel)
    tested_unions.add(novel)
    exact_tests += 1
    lift, weights = _extension_solution(quotient, target_syndrome, novel)
    lift_by_union[novel] = lift
    if lift > best_lift:
      best_lift = lift
      best = {
        "application_indices": list(indices),
        "novel_state_count": len(novel),
        "novel_columns": list(novel),
        "represented_bits": lift,
      }
    if weights is None:
      return lift
    trial = [*survivors, *(
      Signal(f"quotient_state_{number}", column, 0, "relation_cell_output")
      for number, column in enumerate(novel)
    )]
    solved = solve_modular_affine_weights(exponent, trial)
    if solved is None:
      raise AssertionError("quotient hit failed independent decoder solve")
    offset, decoder_weights = solved
    updated = [
      Signal(signal.name, signal.column, weight, signal.kind,
             signal.inputs, signal.phases)
      for signal, weight in zip(trial, decoder_weights)
    ]
    verify(exponent, offset, updated)
    steps = tuple(item.step for item in chosen)
    hit = {
      "application_indices": list(indices),
      "removed_indices": list(removed),
      "removed_names": [source[index].name for index in removed],
      "steps": [asdict(step) for step in steps],
      "novel_state_count": len(novel),
      "novel_columns": list(novel),
      "offset": offset,
      "signals": [asdict(signal) for signal in updated],
      "combined_cell_qubo": _compose(
        type("State", (), {"novel": novel, "steps": steps})(),
        survivors,
        {cell.code: cell for cell in all_cells},
        rows,
      ),
      "radix_variables": 2 * (exponent - 1)
      + sum(signal.kind != "input" for signal in updated),
    }
    return lift

  # Single-cell closures are included both as controls and because they avoid
  # double-counting a pair whose second application contributes no state.
  frontier = []
  for index, span in enumerate(application_spans):
    if obstruction in span:
      lift = test((index,))
      if lift is not None and lift > base_lift:
        frontier.append((lift, index))
      if hit is not None:
        break

  # A cell can solve the first obstruction while a second, high-valuation
  # cell is needed only at the next bit.  Such a second cell has zero action
  # on the original first obstruction and is deliberately absent from the
  # flat MITM index.  Recompile the exact quotient after each improving first
  # cell and join on its *new* obstruction instead.  This is the module-level
  # analogue of staged Hensel lifting, without committing to one decoder.
  if hit is None:
    for _lift, first in sorted(frontier, key=lambda item: (-item[0], item[1])):
      first_application = applications[first]
      extended_matrix = tuple(
        (*row, *(
          (column >> row_index) & 1
          for column in first_application.novel
        ))
        for row_index, row in enumerate(quotient.matrix)
      )
      try:
        extended = compile_full_rank_power_two_quotient(
          extended_matrix, quotient.modulus,
        )
      except ValueError:
        # Dependent output ports need the general Howell quotient.  The flat
        # exact union test remains available; this staged accelerator merely
        # declines that application.
        continue
      extended_target = extended.syndrome(tuple(
        pow(1 + 2 * row, -1, quotient.modulus)
        for row in range(rows)
      ))
      next_lift = min(
        ((value & -value).bit_length() - 1
         for value in extended_target if value),
        default=exponent,
      )
      if next_lift == exponent:
        continue
      next_obstruction = _pack_parity(
        value >> next_lift for value in extended_target
      )
      for second, application in enumerate(applications):
        if second == first:
          continue
        union = tuple(sorted(set(
          first_application.novel + application.novel
        )))
        if len(union) > maximum_novel:
          continue
        second_span = _span(tuple(
          _pack_parity(extended.syndrome(_column_values(column, rows)))
          for column in application.novel
          if column not in first_application.novel
        ))
        if next_obstruction not in second_span:
          continue
        compatible_pairs += 1
        pair_lift = test((first, second))
        if hit is not None:
          break
        # A two-cell state reaching a new 2-adic level is the exact place to
        # try the final singleton in a remove-four/add-three rewrite.  There
        # are only hundreds of singleton applications at r=10, so this stage
        # is small and uses the newly compiled quotient rather than another
        # unrestricted beam layer.
        pair_union = tuple(sorted(set(
          first_application.novel + application.novel
        )))
        if (
            pair_lift is not None
            and pair_lift > next_lift
            and len(pair_union) < maximum_novel
            and (
              pair_lift > third_stage_lift
              or (
                pair_lift == third_stage_lift
                and third_stage_trials < maximum_stage_frontier
              )
            )
        ):
          if pair_lift > third_stage_lift:
            third_stage_lift = pair_lift
            third_stage_trials = 0
          third_stage_trials += 1
          pair_matrix = tuple(
            (*row, *(
              (column >> row_index) & 1 for column in pair_union
            ))
            for row_index, row in enumerate(quotient.matrix)
          )
          try:
            pair_quotient = compile_full_rank_power_two_quotient(
              pair_matrix, quotient.modulus,
            )
          except ValueError:
            pair_quotient = None
          if pair_quotient is not None:
            pair_target = pair_quotient.syndrome(tuple(
              pow(1 + 2 * row, -1, quotient.modulus)
              for row in range(rows)
            ))
            pair_next_lift = min(
              ((value & -value).bit_length() - 1
               for value in pair_target if value),
              default=exponent,
            )
            if pair_next_lift < exponent:
              pair_obstruction = _pack_parity(
                value >> pair_next_lift for value in pair_target
              )
              for third in singleton_indices:
                if third in (first, second):
                  continue
                third_column = applications[third].novel[0]
                if third_column in pair_union:
                  continue
                signature = pair_quotient.syndrome(
                  _column_values(third_column, rows)
                )
                if _pack_parity(signature) != pair_obstruction:
                  continue
                compatible_pairs += 1
                test((first, second, third))
                if hit is not None:
                  break
              if hit is not None:
                break
        if maximum_compatible_pairs and (
            compatible_pairs >= maximum_compatible_pairs
        ):
          break
        if timeout and time.monotonic() - started >= timeout:
          timed_out = True
          break
      if hit is not None or timed_out or (
          maximum_compatible_pairs
          and compatible_pairs >= maximum_compatible_pairs
      ):
        break

  if hit is None and not timed_out and not (
      maximum_compatible_pairs
      and compatible_pairs >= maximum_compatible_pairs
  ):
    seen_pairs = set()
    for right, right_span in enumerate(application_spans):
      for value in right_span:
        if not value:
          continue
        for left in span_index.get(obstruction ^ value, ()): 
          if left > right:
            continue
          pair = (left, right)
          if pair in seen_pairs:
            continue
          seen_pairs.add(pair)
          compatible_pairs += 1
          test(pair)
          if hit is not None:
            break
          if maximum_compatible_pairs and (
              compatible_pairs >= maximum_compatible_pairs
          ):
            break
          if timeout and time.monotonic() - started >= timeout:
            timed_out = True
            break
        if hit is not None or timed_out or (
            maximum_compatible_pairs
            and compatible_pairs >= maximum_compatible_pairs
        ):
          break
      if hit is not None or timed_out or (
          maximum_compatible_pairs
          and compatible_pairs >= maximum_compatible_pairs
      ):
        break

  pair_cap_reached = bool(
    maximum_compatible_pairs
    and compatible_pairs >= maximum_compatible_pairs
  )
  status = "sat" if hit is not None else (
    "timeout" if timed_out else ("bounded" if pair_cap_reached else "exhausted")
  )
  return {
    "format": "cryptoqubo.dyadic-quotient-module-cells.v1",
    "status": status,
    "verified": hit is not None,
    "scope": (
      "one or two complete 3-input/2-output relation cells whose inputs are "
      "surviving coordinates; first-obstruction joining uses the sufficient "
      "high-valuation coefficient branch"
    ),
    "exponent": exponent,
    "modulus": 1 << exponent,
    "removal_count": removal_count,
    "removal_index": removal_index,
    "removed_indices": list(removed),
    "survivor_count": len(survivors),
    "quotient_rows": len(quotient.free_rows),
    "base_represented_bits": base_lift,
    "obstruction_weight": obstruction.bit_count(),
    "available_relation_cells": len(all_cells),
    "used_relation_cells": len(cells),
    "unique_applications": len(applications),
    "unique_candidate_columns": len(column_signature),
    "compatible_pairs": compatible_pairs,
    "singleton_applications": len(singleton_indices),
    "third_stage_trials": third_stage_trials,
    "exact_module_tests": exact_tests,
    "best_represented_bits": best_lift,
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
  parser.add_argument("--library-size", type=int, default=0,
                      help="0 uses the complete functional cell quotient")
  parser.add_argument("--maximum-compatible-pairs", type=int, default=0)
  parser.add_argument("--maximum-stage-frontier", type=int, default=64)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(
    args.exponent, args.removal_count, args.removal_index,
    args.maximum_novel, args.library_size,
    args.maximum_compatible_pairs, args.maximum_stage_frontier, args.timeout,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "exponent", "removal_index", "status", "verified",
    "unique_applications", "compatible_pairs", "exact_module_tests",
    "best_represented_bits", "seconds",
  )}))


if __name__ == "__main__":
  main()
