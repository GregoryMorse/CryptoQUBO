#!/usr/bin/env python3
"""Exact/verified two-cell cascade resynthesis of dyadic state windows."""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import asdict
import itertools
import json
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system
from sat_qubo.relation_cell_catalog import (
  VectorRelationCell, bounded_vector_relation_cells,
)
from scripts.derive_dyadic_compact_state_lift import solve_modular_affine_weights
from scripts.derive_dyadic_quadratic_gate_lift import Signal, verify
from scripts.search_dyadic_majority_cut_rewrites import (
  _build_verified_source, _closure_correct_removals,
)
from scripts.search_dyadic_vector_cell_windows import (
  _remap_survivors, bind_output_columns, scalar_truth_code, truth_column,
)


def _essential_inputs(truth_code: int) -> int:
  return sum(
    any(
      ((truth_code >> word) & 1)
      != ((truth_code >> (word ^ (1 << bit))) & 1)
      for word in range(8)
    )
    for bit in range(3)
  )


def information_rich_cells(
    coefficient_bound: int, limit: int,
) -> tuple[VectorRelationCell, ...]:
  cells = bounded_vector_relation_cells(coefficient_bound)

  def score(cell: VectorRelationCell):
    first = scalar_truth_code(cell.code, 0)
    second = scalar_truth_code(cell.code, 1)
    essential = len({
      bit for bit in range(3)
      if any(
        ((code >> word) & 1) != ((code >> (word ^ (1 << bit))) & 1)
        for code in (first, second) for word in range(8)
      )
    })
    nonconstant = sum(code not in (0, 255) for code in (first, second))
    distinct = int(first != second)
    balance = sum(abs(code.bit_count() - 4) for code in (first, second))
    return (-essential, -nonconstant, -distinct, balance,
            cell.nnz, cell.l1_norm, cell.code)

  ranked_layers = {}
  for cell in cells:
    layer = max(
      2, 1 << max(0, (max(1, cell.coefficient_bound) - 1).bit_length()),
    )
    ranked_layers.setdefault(layer, []).append(cell)
  for layer in ranked_layers:
    ranked_layers[layer].sort(key=score)
  # A global sparsity sort lets Q2 monopolize every Q4/Q8 portfolio.  Round
  # robin across the cell's minimum observed coefficient layer so composed
  # searches actually exercise relations unlocked by the requested cap.
  selected_list = []
  cursor = 0
  layers = sorted(ranked_layers)
  while len(selected_list) < limit:
    advanced = False
    for layer in layers:
      bucket = ranked_layers[layer]
      if cursor < len(bucket):
        selected_list.append(bucket[cursor])
        advanced = True
        if len(selected_list) == limit:
          break
    if not advanced:
      break
    cursor += 1
  selected = tuple(selected_list)
  if not selected:
    raise ValueError("relation-cell library is empty")
  return selected


def _fold_sum(records: tuple[dict, ...]) -> dict:
  constant = 0
  linear = {}
  quadratic = {}
  for record in records:
    variables = record["distinct_variables"]
    constant += record["constant"]
    for local, value in enumerate(record["linear"]):
      variable = variables[local]
      linear[variable] = linear.get(variable, 0) + value
    for first, second, value in record["quadratic"]:
      edge = tuple(sorted((variables[first], variables[second])))
      quadratic[edge] = quadratic.get(edge, 0) + value
  values = [constant, *linear.values(), *quadratic.values()]
  return {
    "constant": constant,
    "linear": [[variable, value] for variable, value in sorted(linear.items())
               if value],
    "quadratic": [[first, second, value]
                  for (first, second), value in sorted(quadratic.items())
                  if value],
    "maximum_absolute_coefficient": max(map(abs, values), default=0),
    "nnz": sum(value != 0 for value in values),
    "l1_norm": sum(abs(value) for value in values),
  }


def _admit_decoder_set(
    seen: set[tuple[int, ...]], novel: tuple[int, ...],
    combined_qubo: dict, coefficient_bound: int,
) -> bool:
  """Admit a Boolean column set only after its technology realization fits."""
  if novel in seen or (
      combined_qubo["maximum_absolute_coefficient"] > coefficient_bound
  ):
    return False
  seen.add(novel)
  return True


def search(
    exponent: int,
    removal_count: int,
    removal_index: int,
    coefficient_bound: int,
    library_size: int,
    backend: str,
    timeout: float,
) -> dict:
  exponent, _offset, source = _build_verified_source(exponent)
  removals = _closure_correct_removals(source, removal_count)
  if not 0 <= removal_index < len(removals):
    raise ValueError("removal index outside closure-correct window list")
  removed = removals[removal_index]
  survivors, survivor_source_indices = _remap_survivors(source, removed)
  rows = 1 << (exponent - 1)
  modulus = 1 << exponent
  targets = tuple(pow(1 + 2 * row, -1, modulus) for row in range(rows))
  library = information_rich_cells(coefficient_bound, library_size)
  base_columns = ((1 << rows) - 1, *(signal.column for signal in survivors))
  base_rows = tuple(
    tuple((column >> row) & 1 for column in base_columns)
    for row in range(rows)
  )
  started = time.monotonic()
  tested = 0
  generated = 0
  result = None
  triples_completed = 0
  seen_novel_sets = set()

  for selected in itertools.combinations(range(len(survivors)), 3):
    input_columns = tuple(survivors[index].column for index in selected)
    first_scalar_cache = {}
    for cell in library:
      first_codes = (
        scalar_truth_code(cell.code, 0), scalar_truth_code(cell.code, 1),
      )
      first_outputs = tuple(
        first_scalar_cache.setdefault(
          code, truth_column(input_columns, code, rows),
        )
        for code in first_codes
      )
      for extra_index, extra_signal in enumerate(survivors):
        second_inputs = (*first_outputs, extra_signal.column)
        second_scalar_cache = {}
        for second_cell in library:
          if timeout and time.monotonic() - started >= timeout:
            break
          generated += 1
          second_codes = (
            scalar_truth_code(second_cell.code, 0),
            scalar_truth_code(second_cell.code, 1),
          )
          second_outputs = tuple(
            second_scalar_cache.setdefault(
              code, truth_column(second_inputs, code, rows),
            )
            for code in second_codes
          )
          all_outputs = (*first_outputs, *second_outputs)
          bound = bind_output_columns(all_outputs, survivors, rows)
          if bound is None:
            continue
          novel, all_bindings, all_phases = bound
          if not novel or len(novel) >= removal_count \
              or novel in seen_novel_sets:
            continue
          first_bindings = all_bindings[:2]
          second_bindings = all_bindings[2:]
          first_phases = all_phases[:2]
          second_phases = all_phases[2:]
          first_qubo = cell.identified_qubo(
            (*selected, *first_bindings), (0, 0, 0, *first_phases),
          )
          second_qubo = second_cell.identified_qubo((
            *first_bindings, extra_index, *second_bindings,
          ), (*first_phases, 0, *second_phases))
          combined_qubo = _fold_sum((first_qubo, second_qubo))
          # Decoder feasibility depends only on the exposed column set, but
          # technology feasibility depends on the concrete pair of cells.
          # Deduplicate only after finding a cap-compatible realization.
          if not _admit_decoder_set(
              seen_novel_sets, novel, combined_qubo, coefficient_bound,
          ):
            continue
          tested += 1
          if backend == "exact":
            matrix = tuple(
              (*base_row, *((column >> row) & 1 for column in novel))
              for row, base_row in enumerate(base_rows)
            )
            solved = solve_power_of_two_modular_linear_system(
              matrix, targets, modulus,
            )
            values = solved.particular if solved is not None else None
          elif backend == "gf2-lift":
            trial = [*survivors, *(
              Signal(f"cascade_{number}", column, 0, "vector_cell_output")
              for number, column in enumerate(novel)
            )]
            solved = solve_modular_affine_weights(exponent, trial)
            values = (solved[0], *solved[1]) if solved is not None else None
          else:
            raise ValueError("backend must be exact or gf2-lift")
          if values is None:
            if timeout and time.monotonic() - started >= timeout:
              break
            continue
          offset = values[0]
          signal_weights = values[1:1 + len(survivors)]
          output_weights = values[1 + len(survivors):]
          updated = [
            Signal(signal.name, signal.column, weight, signal.kind,
                   signal.inputs, signal.phases)
            for signal, weight in zip(survivors, signal_weights)
          ]
          for number, (column, weight) in enumerate(zip(novel, output_weights)):
            updated.append(Signal(
              f"cascade_output_{number}", column, weight,
              "vector_cell_output",
            ))
          verify(exponent, offset, updated)
          result = {
            "removed_indices": list(removed),
            "removed_names": [source[index].name for index in removed],
            "survivor_source_indices": survivor_source_indices,
            "first_cell": cell.record(),
            "first_input_indices": list(selected),
            "first_input_names": [survivors[index].name for index in selected],
            "first_output_bindings": list(first_bindings),
            "first_output_phases": list(first_phases),
            "second_cell": second_cell.record(),
            "second_extra_input_index": extra_index,
            "second_extra_input_name": extra_signal.name,
            "second_output_bindings": list(second_bindings),
            "second_output_phases": list(second_phases),
            "combined_cell_qubo": combined_qubo,
            "novel_output_count": len(novel),
            "offset": offset,
            "signals": [asdict(signal) for signal in updated],
            "radix_variables": 2 * (exponent - 1) + sum(
              signal.kind != "input" for signal in updated
            ),
          }
          break
        if result is not None or (
            timeout and time.monotonic() - started >= timeout
        ):
          break
      if result is not None or (
          timeout and time.monotonic() - started >= timeout
      ):
        break
    if result is not None:
      break
    if timeout and time.monotonic() - started >= timeout:
      break
    triples_completed += 1

  elapsed = time.monotonic() - started
  total_triples = len(tuple(itertools.combinations(range(len(survivors)), 3)))
  return {
    "format": "cryptoqubo.dyadic-vector-cell-cascade.v1",
    "status": "sat" if result is not None else (
      "exhausted" if triples_completed == total_triples else "timeout"
    ),
    "verified": result is not None,
    "backend": backend,
    "exponent": exponent,
    "removal_count": removal_count,
    "removal_index": removal_index,
    "closure_correct_removal_sets": len(removals),
    "coefficient_bound": coefficient_bound,
    "library_size": len(library),
    "library_codes": [cell.code for cell in library],
    "library_actual_bound_histogram": dict(sorted(Counter(
      cell.coefficient_bound for cell in library
    ).items())),
    "input_triples": total_triples,
    "input_triples_completed": triples_completed,
    "generated_compositions": generated,
    "distinct_decoder_tests": tested,
    "seconds": elapsed,
    "result": result,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--exponent", type=int, required=True)
  parser.add_argument("--removal-count", type=int, default=4)
  parser.add_argument("--removal-index", type=int, required=True)
  parser.add_argument("--coefficient-bound", type=int, choices=(2, 4, 8, 16),
                      default=4)
  parser.add_argument("--library-size", type=int, default=16)
  parser.add_argument("--backend", choices=("exact", "gf2-lift"),
                      default="gf2-lift")
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(
    args.exponent, args.removal_count, args.removal_index,
    args.coefficient_bound, args.library_size, args.backend, args.timeout,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload.get(key) for key in (
    "exponent", "removal_count", "removal_index", "status", "verified",
    "input_triples_completed", "generated_compositions",
    "distinct_decoder_tests", "seconds",
  )}))


if __name__ == "__main__":
  main()
