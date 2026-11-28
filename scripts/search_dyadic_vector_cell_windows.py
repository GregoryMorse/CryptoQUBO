#!/usr/bin/env python3
"""Exact dyadic state-window resynthesis with bounded 3x2 cell catalogs.

For every requested dependency-closed three-state cut, the search retains the
rest of a verified affine inverse DAG and inserts one deterministic relation
cell F:{0,1}^3->{0,1}^2 from a complete bounded-coefficient census.  At Q2,
all 1,628 labeled maps represented by the 185 feasible safe-permutation
classes are available; the Q4/Q8/Q16 layers strictly extend this library.
The affine decoder is refit by the exact power-of-two modular solver; any hit
is exhaustively verified against an independently audited integer cell.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict
import itertools
import json
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.enumerate_vector_output_q2_cells import output_word
from scripts.search_dyadic_majority_cut_rewrites import (
  _build_verified_source, _closure_correct_removals,
)
from scripts.derive_dyadic_compact_state_lift import (
  solve_modular_affine_weights,
)
from scripts.derive_dyadic_quadratic_gate_lift import Signal, verify
from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system
from sat_qubo.relation_cell_catalog import bounded_vector_relation_cells


CATALOG = ROOT / "sat_qubo/data/qubo_zero_aux_vector_cells_q2.json"


def labeled_maxq2_maps(path: Path = CATALOG) -> tuple[tuple[int, int], ...]:
  """Return (labeled code, canonical code), complete and duplicate-free."""
  payload = json.loads(path.read_text(encoding="utf-8"))
  if payload.get("format") != "cryptoqubo.vector-output-q2-cell-census.v1":
    raise ValueError("unexpected vector-cell catalog format")
  result = []
  for record in payload["records"]:
    if record["status"] != "sat":
      continue
    if not record["verified"]:
      raise AssertionError("SAT vector-cell class is not verified")
    result.extend(
      (int(member), int(record["canonical_code"]))
      for member in record["orbit_members"]
    )
  result.sort()
  if len(result) != 1628 or len({code for code, _ in result}) != 1628:
    raise AssertionError("expected exactly 1,628 labeled max-Q2 maps")
  return tuple(result)


def scalar_truth_code(vector_code: int, output: int) -> int:
  return sum(
    ((output_word(vector_code, word) >> output) & 1) << word
    for word in range(8)
  )


def truth_column(
    input_columns: tuple[int, int, int], truth_code: int, rows: int,
) -> int:
  result = 0
  for row in range(rows):
    word = sum(((column >> row) & 1) << bit
               for bit, column in enumerate(input_columns))
    result |= ((truth_code >> word) & 1) << row
  return result


def _remap_survivors(
    signals: list[Signal], removed: tuple[int, ...],
) -> tuple[list[Signal], list[int]]:
  survivor_indices = [index for index in range(len(signals))
                      if index not in removed]
  old_to_new = {old: new for new, old in enumerate(survivor_indices)}
  survivors = [
    Signal(
      signals[old].name, signals[old].column, signals[old].weight,
      signals[old].kind,
      tuple(old_to_new[parent] for parent in signals[old].inputs),
      signals[old].phases,
    )
    for old in survivor_indices
  ]
  return survivors, survivor_indices


def bind_output_columns(
    output_columns: tuple[int, ...], survivors: list[Signal], rows: int,
) -> tuple[tuple[int, ...], tuple[int, ...], tuple[int, ...]] | None:
  """Bind columns modulo free complementation, returning novel states/ports."""
  full = (1 << rows) - 1
  if any(column in (0, full) for column in output_columns):
    # Constant-port substitution is deliberately outside this mapper version.
    return None
  existing = {}
  for index, signal in enumerate(survivors):
    existing.setdefault(signal.column, (index, 0))
    existing.setdefault(full ^ signal.column, (index, 1))
  novel = []
  novel_index = {}
  bindings = []
  phases = []
  for column in output_columns:
    known = existing.get(column)
    if known is not None:
      binding, phase = known
    else:
      complement = full ^ column
      representative = min(column, complement)
      phase = int(column != representative)
      if representative not in novel_index:
        novel_index[representative] = len(survivors) + len(novel)
        novel.append(representative)
      binding = novel_index[representative]
    bindings.append(binding)
    phases.append(phase)
  return tuple(novel), tuple(bindings), tuple(phases)


def search(
    exponent: int,
    removal_count: int,
    removal_index: int,
    timeout: float,
    maximum_input_signals: int = 0,
    backend: str = "exact",
    coefficient_bound: int = 2,
    ranking: str = "code",
    cell_order: str = "code",
    map_offset: int = 0,
    maps_per_triple: int = 0,
) -> dict:
  exponent, _source_offset, source = _build_verified_source(exponent)
  removals = _closure_correct_removals(source, removal_count)
  if not 0 <= removal_index < len(removals):
    raise ValueError(
      f"removal index must be in 0..{len(removals) - 1}"
    )
  removed = removals[removal_index]
  removed_columns = tuple(source[index].column for index in removed)
  survivors, survivor_indices = _remap_survivors(source, removed)
  rows = 1 << (exponent - 1)
  modulus = 1 << exponent
  targets = tuple(pow(1 + 2 * row, -1, modulus) for row in range(rows))
  all_cells = bounded_vector_relation_cells(coefficient_bound)
  available_at_bound = len(all_cells)
  if cell_order == "sparse":
    all_cells = tuple(sorted(
      all_cells, key=lambda cell: (cell.nnz, cell.l1_norm, cell.code),
    ))
  elif cell_order == "new":
    if coefficient_bound == 2:
      raise ValueError("maxQ2 has no lower catalog layer")
    lower_bound = 2 if coefficient_bound == 4 else 4
    lower_codes = {
      cell.code for cell in bounded_vector_relation_cells(lower_bound)
    }
    all_cells = tuple(sorted(
      (cell for cell in all_cells if cell.code not in lower_codes),
      key=lambda cell: (cell.nnz, cell.l1_norm, cell.code),
    ))
  elif cell_order != "code":
    raise ValueError("cell order must be code, sparse, or new")
  stop = map_offset + maps_per_triple if maps_per_triple else None
  cells = all_cells[map_offset:stop]
  if not cells:
    raise ValueError("selected relation-cell slice is empty")
  maps = tuple((cell.code, cell.canonical_code) for cell in cells)
  cells_by_code = {cell.code: cell for cell in cells}
  base_columns = ((1 << rows) - 1, *(signal.column for signal in survivors))
  base_rows = tuple(
    tuple((column >> row) & 1 for column in base_columns)
    for row in range(rows)
  )
  input_indices = tuple(range(len(survivors)))
  if maximum_input_signals:
    input_indices = input_indices[:maximum_input_signals]
  input_triples = tuple(itertools.combinations(input_indices, 3))

  started = time.monotonic()
  tested = 0
  distinct_pairs = 0
  result = None
  triples_completed = 0
  for selected in input_triples:
    columns = tuple(survivors[index].column for index in selected)
    scalar_cache = {
      code: truth_column(columns, code, rows)
      for code in {
        scalar_truth_code(vector_code, output)
        for vector_code, _canonical in maps for output in (0, 1)
      }
    }
    pair_records = {}
    for vector_code, canonical_code in maps:
      first_code = scalar_truth_code(vector_code, 0)
      second_code = scalar_truth_code(vector_code, 1)
      output_columns = (
        scalar_cache[first_code], scalar_cache[second_code],
      )
      bound = bind_output_columns(output_columns, survivors, rows)
      if bound is None:
        continue
      novel, output_bindings, output_phases = bound
      if not novel or len(novel) > 2:
        continue
      # Removing three states and adding at most two is a strict improvement.
      cell = cells_by_code[vector_code]
      identified = cell.identified_qubo(
        (*selected, *output_bindings), (0, 0, 0, *output_phases),
      )
      if identified["maximum_absolute_coefficient"] > coefficient_bound:
        continue
      pair_records.setdefault(
        novel,
        (vector_code, canonical_code, first_code, second_code,
         output_bindings, output_phases, identified),
      )
    distinct_pairs += len(pair_records)
    ordered_records = list(pair_records.items())
    if ranking == "removed-distance":
      ordered_records.sort(key=lambda item: (
        sum(
          min((column ^ removed_column).bit_count()
              for removed_column in removed_columns)
          for column in item[0]
        ),
        item[1][0],
      ))
    elif ranking != "code":
      raise ValueError("ranking must be code or removed-distance")
    for novel, metadata in ordered_records:
      if timeout and time.monotonic() - started >= timeout:
        break
      tested += 1
      if backend == "exact":
        matrix = tuple(
          (*base_row, *((column >> row) & 1 for column in novel))
          for row, base_row in enumerate(base_rows)
        )
        exact_solution = solve_power_of_two_modular_linear_system(
          matrix, targets, modulus,
        )
        values = exact_solution.particular if exact_solution is not None else None
      elif backend == "gf2-lift":
        trial = [*survivors, *(
          Signal(f"candidate_{number}", column, 0, "vector_cell_output")
          for number, column in enumerate(novel)
        )]
        lifted = solve_modular_affine_weights(exponent, trial)
        values = (lifted[0], *lifted[1]) if lifted is not None else None
      else:
        raise ValueError("backend must be exact or gf2-lift")
      if values is None:
        continue
      (vector_code, canonical_code, first_code, second_code,
       output_bindings, output_phases, identified) = metadata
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
          f"vector_cell_{vector_code}_out{number}", column, weight,
          "vector_cell_output", selected, (first_code, second_code),
        ))
      verify(exponent, offset, updated)
      cell = cells_by_code[vector_code]
      cell.audit()
      result = {
        "removed_indices": list(removed),
        "removed_names": [source[index].name for index in removed],
        "survivor_source_indices": survivor_indices,
        "cell_inputs": list(selected),
        "cell_input_names": [survivors[index].name for index in selected],
        "vector_code": vector_code,
        "canonical_code": canonical_code,
        "output_truth_codes": [first_code, second_code],
        "output_signal_bindings": list(output_bindings),
        "output_signal_phases": list(output_phases),
        "novel_output_count": len(novel),
        "cell_certificate": cell.record(),
        "identified_cell_qubo": identified,
        "offset": offset,
        "signals": [asdict(signal) for signal in updated],
        "radix_variables": 2 * (exponent - 1) + sum(
          signal.kind != "input" for signal in updated
        ),
      }
      break
    if result is not None:
      break
    if timeout and time.monotonic() - started >= timeout:
      break
    triples_completed += 1

  elapsed = time.monotonic() - started
  return {
    "format": "cryptoqubo.dyadic-vector-cell-window.v1",
    "backend": backend,
    "status": "sat" if result is not None else (
      ("exhausted" if len(cells) == len(all_cells) else "not_found")
      if triples_completed == len(input_triples) else "timeout"
    ),
    "verified": result is not None,
    "exponent": exponent,
    "modulus": modulus,
    "source_state_count": sum(s.kind != "input" for s in source),
    "removal_count": removal_count,
    "removal_index": removal_index,
    "closure_correct_removal_sets": len(removals),
    "removed_indices": list(removed),
    "removed_names": [source[index].name for index in removed],
    "available_input_signals": len(input_indices),
    "input_triples": len(input_triples),
    "input_triples_completed": triples_completed,
    "labeled_relation_maps": len(maps),
    "coefficient_bound": coefficient_bound,
    "ranking": ranking,
    "cell_order": cell_order,
    "map_offset": map_offset,
    "maps_per_triple": maps_per_triple,
    "total_labeled_maps_at_bound": len(all_cells),
    "available_labeled_maps_at_bound": available_at_bound,
    "distinct_output_pairs_seen": distinct_pairs,
    "exact_decoder_tests": tested,
    "seconds": elapsed,
    "result": result,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--exponent", type=int, required=True)
  parser.add_argument("--removal-count", type=int, default=3)
  parser.add_argument("--removal-index", type=int, required=True)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--maximum-input-signals", type=int, default=0)
  parser.add_argument("--backend", choices=("exact", "gf2-lift"),
                      default="exact")
  parser.add_argument("--coefficient-bound", type=int, choices=(2, 4, 8, 16),
                      default=2)
  parser.add_argument("--ranking", choices=("code", "removed-distance"),
                      default="code")
  parser.add_argument("--cell-order", choices=("code", "sparse", "new"),
                      default="code")
  parser.add_argument("--map-offset", type=int, default=0)
  parser.add_argument("--maps-per-triple", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(
    args.exponent, args.removal_count, args.removal_index, args.timeout,
    args.maximum_input_signals,
    args.backend,
    args.coefficient_bound,
    args.ranking,
    args.cell_order,
    args.map_offset,
    args.maps_per_triple,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload.get(key) for key in (
    "exponent", "removal_index", "status", "verified",
    "input_triples_completed", "exact_decoder_tests", "seconds",
  )}))


if __name__ == "__main__":
  main()
