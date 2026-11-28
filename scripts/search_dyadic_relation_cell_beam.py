#!/usr/bin/env python3
"""Feasibility-first multi-cell DAG resynthesis of dyadic inverse states.

This search deliberately imposes no coefficient cap.  It starts from a
dependency-closed cut of a verified inverse chart, grows a DAG from the exact
complete 3-input/2-output quadratic relation-cell alphabet, hashes states by
their exposed truth columns (modulo free complementation), and refits the
affine decoder after every beam layer.  Coefficients are composed only after a
structural hit has been found and exhaustively verified.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
import itertools
import json
import heapq
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.relation_cell_catalog import (  # noqa: E402
  VectorRelationCell, unbounded_vector_relation_cells,
)
from sat_qubo.modular_qubo import (  # noqa: E402
  solve_power_of_two_modular_linear_system,
)
from scripts.derive_dyadic_compact_state_lift import (  # noqa: E402
  solve_modular_affine_weights,
)
from scripts.derive_dyadic_quadratic_gate_lift import (  # noqa: E402
  BinarySpan, Signal, verify,
)
from scripts.search_dyadic_majority_cut_rewrites import (  # noqa: E402
  _build_verified_source, _closure_correct_removals,
)
from scripts.search_dyadic_vector_cell_windows import (  # noqa: E402
  _remap_survivors, scalar_truth_code,
)


@dataclass(frozen=True)
class Step:
  code: int
  input_columns: tuple[int, int, int]
  output_columns: tuple[int, int]


@dataclass(frozen=True)
class BeamState:
  novel: tuple[int, ...]
  steps: tuple[Step, ...]


def _cell_score(cell: VectorRelationCell) -> tuple:
  scalar = (scalar_truth_code(cell.code, 0), scalar_truth_code(cell.code, 1))
  essential = len({
    bit for bit in range(3)
    if any(
      ((code >> word) & 1) != ((code >> (word ^ (1 << bit))) & 1)
      for code in scalar for word in range(8)
    )
  })
  nonconstant = sum(code not in (0, 255) for code in scalar)
  distinct = int(scalar[0] not in (scalar[1], scalar[1] ^ 255))
  balance = sum(abs(code.bit_count() - 4) for code in scalar)
  return (-essential, -nonconstant, -distinct, balance,
          cell.nnz, cell.l1_norm, cell.code)


def _functional_quotient(
    cells: tuple[VectorRelationCell, ...],
) -> tuple[VectorRelationCell, ...]:
  """Quotient output swap/complement, which cannot change exposed state sets."""
  best = {}
  for cell in cells:
    scalar = tuple(sorted(
      min(code, code ^ 255)
      for code in (scalar_truth_code(cell.code, 0),
                   scalar_truth_code(cell.code, 1))
    ))
    incumbent = best.get(scalar)
    if incumbent is None or _cell_score(cell) < _cell_score(incumbent):
      best[scalar] = cell
  return tuple(sorted(best.values(), key=_cell_score))


def _physical(column: int, full: int) -> tuple[int, int] | None:
  if column in (0, full):
    return None
  representative = min(column, full ^ column)
  return representative, int(column != representative)


def _truth_column_fast(
    inputs: tuple[int, int, int], truth_code: int, full: int,
) -> int:
  """Evaluate a 3-input truth table using eight packed bit intersections."""
  complements = tuple(full ^ column for column in inputs)
  result = 0
  for word in range(8):
    if not (truth_code >> word) & 1:
      continue
    term = full
    for bit in range(3):
      term &= inputs[bit] if (word >> bit) & 1 else complements[bit]
    result |= term
  return result


def _fold_sum(records: tuple[dict, ...]) -> dict:
  constant = 0
  linear: dict[int, int] = {}
  quadratic: dict[tuple[int, int], int] = {}
  for record in records:
    variables = record["distinct_variables"]
    constant += int(record["constant"])
    for local, value in enumerate(record["linear"]):
      variable = variables[local]
      linear[variable] = linear.get(variable, 0) + int(value)
    for first, second, value in record["quadratic"]:
      edge = tuple(sorted((variables[first], variables[second])))
      quadratic[edge] = quadratic.get(edge, 0) + int(value)
  linear = {key: value for key, value in linear.items() if value}
  quadratic = {key: value for key, value in quadratic.items() if value}
  values = [constant, *linear.values(), *quadratic.values()]
  return {
    "constant": constant,
    "linear": [[key, value] for key, value in sorted(linear.items())],
    "quadratic": [[first, second, value]
                  for (first, second), value in sorted(quadratic.items())],
    "maximum_absolute_coefficient": max(map(abs, values), default=0),
    "nnz": sum(value != 0 for value in values),
    "l1_norm": sum(map(abs, values)),
  }


def _rank(
    state: BeamState,
    survivors: list[Signal],
    removed_columns: tuple[int, ...],
    full: int,
    exponent: int,
    targets: tuple[int, ...],
    lift_cache: dict[tuple[int, ...], tuple[int, int]],
    exact_rank: bool = False,
) -> tuple:
  available = (full, *(signal.column for signal in survivors), *state.novel)
  span = BinarySpan(tuple(available))
  lift = lift_cache.get(state.novel)
  if lift is None:
    represented = [0] * len(targets)
    for bit in range(exponent):
      scale = 1 << bit
      modulus = scale << 1
      error = 0
      for row, target in enumerate(targets):
        if (target - represented[row]) % modulus:
          error |= 1 << row
      remainder, provenance = span.reduce(error)
      if remainder:
        lift = (bit, remainder.bit_count())
        break
      for index, column in enumerate(available):
        if not provenance & (1 << index):
          continue
        for row in range(len(targets)):
          represented[row] += scale * ((column >> row) & 1)
    else:
      lift = (exponent, 0)
    if exact_rank:
      matrix = tuple(
        tuple((column >> row) & 1 for column in available)
        for row in range(len(targets))
      )
      low = 0
      high = exponent + 1
      while high - low > 1:
        middle = (low + high) // 2
        solved = solve_power_of_two_modular_linear_system(
          matrix, targets, 1 << middle,
        )
        if solved is None:
          high = middle
        else:
          low = middle
      # Preserve the cheap residual only as a tie-breaker.  The leading lift
      # depth now carries the complete modular solution space.
      lift = (low, lift[1])
    lift_cache[state.novel] = lift
  removed_physical = tuple(min(column, full ^ column)
                           for column in removed_columns)
  recovered = sum(span.reduce(column)[0] == 0 for column in removed_physical)
  candidates = tuple(signal.column for signal in survivors) + state.novel
  distance = sum(
    min((column ^ candidate).bit_count() for candidate in candidates)
    for column in removed_physical
  )
  return (-lift[0], lift[1], -recovered, distance,
          len(state.novel), len(state.steps), state.novel)


def _balanced_beam(
    ordered: list[BeamState], width: int,
) -> tuple[BeamState, ...]:
  """Keep state-count strata alive so two one-output steps are reachable."""
  buckets: dict[int, list[BeamState]] = {}
  for state in ordered:
    buckets.setdefault(len(state.novel), []).append(state)
  selected = []
  cursor = 0
  while len(selected) < width:
    advanced = False
    for size in sorted(buckets):
      bucket = buckets[size]
      if cursor < len(bucket):
        selected.append(bucket[cursor])
        advanced = True
        if len(selected) == width:
          break
    if not advanced:
      break
    cursor += 1
  return tuple(selected)


def _successors(
    state: BeamState,
    survivors: list[Signal],
    cells: tuple[VectorRelationCell, ...],
    rows: int,
    maximum_novel: int,
    input_shard_count: int = 1,
    input_shard_index: int = 0,
):
  full = (1 << rows) - 1
  available = tuple(signal.column for signal in survivors) + state.novel
  available_set = set(available)
  seen: set[tuple[int, ...]] = set()
  scalar_pairs = tuple((
    cell, scalar_truth_code(cell.code, 0), scalar_truth_code(cell.code, 1),
  ) for cell in cells)
  for ordinal, selected in enumerate(
      itertools.combinations(range(len(available)), 3)
  ):
    if ordinal % input_shard_count != input_shard_index:
      continue
    inputs = tuple(available[index] for index in selected)
    scalar_cache = tuple(
      _truth_column_fast(inputs, truth_code, full) for truth_code in range(256)
    )
    for cell, first_code, second_code in scalar_pairs:
      outputs = (scalar_cache[first_code], scalar_cache[second_code])
      physical = tuple(_physical(column, full) for column in outputs)
      # Literal specialization is a separate technology operation; this first
      # complete beam uses cells whose two exposed output ports remain Boolean.
      if any(item is None for item in physical):
        continue
      additions = tuple(sorted({
        item[0] for item in physical if item[0] not in available_set
      }))
      if not additions:
        continue
      novel = tuple(sorted((*state.novel, *additions)))
      if len(novel) > maximum_novel or novel in seen:
        continue
      seen.add(novel)
      yield BeamState(novel, (*state.steps, Step(cell.code, inputs, outputs)))


def _compose(
    state: BeamState,
    survivors: list[Signal],
    cells_by_code: dict[int, VectorRelationCell],
    rows: int,
) -> dict:
  full = (1 << rows) - 1
  representatives = tuple(signal.column for signal in survivors) + state.novel
  variable_by_column = {column: index for index, column in enumerate(representatives)}
  binding_by_column = {}
  for index, column in enumerate(representatives):
    binding_by_column.setdefault(column, (index, 0))
    binding_by_column.setdefault(full ^ column, (index, 1))
  records = []
  for step in state.steps:
    input_ports = tuple(variable_by_column[column] for column in step.input_columns)
    if any(column in (0, full) for column in step.output_columns):
      raise AssertionError("constant output entered the nonconstant beam")
    output_physical = tuple(binding_by_column[column]
                            for column in step.output_columns)
    output_ports = tuple(item[0] for item in output_physical)
    output_phases = tuple(item[1] for item in output_physical)
    records.append(cells_by_code[step.code].identified_qubo(
      (*input_ports, *output_ports), (0, 0, 0, *output_phases),
    ))
  return _fold_sum(tuple(records))


def search(
    exponent: int,
    removal_count: int,
    removal_index: int,
    depth: int,
    beam_width: int,
    library_size: int,
    maximum_novel: int,
    timeout: float,
    exact_rank: bool = False,
) -> dict:
  exponent, _source_offset, source = _build_verified_source(exponent)
  removals = _closure_correct_removals(source, removal_count)
  if not 0 <= removal_index < len(removals):
    raise ValueError("removal index outside closure-correct removal list")
  removed = removals[removal_index]
  removed_columns = tuple(source[index].column for index in removed)
  survivors, survivor_indices = _remap_survivors(source, removed)
  rows = 1 << (exponent - 1)
  full = (1 << rows) - 1
  targets = tuple(pow(1 + 2 * row, -1, 1 << exponent) for row in range(rows))
  labeled_cell_count = len(unbounded_vector_relation_cells())
  all_cells = _functional_quotient(unbounded_vector_relation_cells())
  cells = all_cells[:library_size] if library_size else all_cells
  cells_by_code = {cell.code: cell for cell in all_cells}
  maximum_novel = maximum_novel or removal_count - 1
  beam = (BeamState((), ()),)
  globally_seen = {()}
  lift_cache: dict[tuple[int, ...], tuple[int, int]] = {}
  generated = 0
  decoder_tests = 0
  streaming_prunes = 0
  started = time.monotonic()
  hit = None

  for layer in range(1, depth + 1):
    candidates: dict[tuple[int, ...], BeamState] = {}
    candidate_cap = max(beam_width * 32, beam_width)
    retained_after_prune = max(beam_width * 8, beam_width)
    timed_out = False
    for state in beam:
      for successor in _successors(
          state, survivors, cells, rows, maximum_novel,
      ):
        generated += 1
        if successor.novel in globally_seen or successor.novel in candidates:
          continue
        candidates[successor.novel] = successor
        if len(candidates) >= candidate_cap:
          pruned = heapq.nsmallest(
            retained_after_prune,
            candidates.values(),
            key=lambda item: _rank(
              item, survivors, removed_columns, full,
              exponent, targets, lift_cache,
              # Streaming is only a memory guard.  Applying full Howell
              # reduction at every repeated guard would dominate generation;
              # exact staged ranking is applied to the surviving pool below.
              False,
            ),
          )
          candidates = {item.novel: item for item in pruned}
          streaming_prunes += 1
        if timeout and time.monotonic() - started >= timeout:
          timed_out = True
          break
      if timed_out:
        break
    ordered = sorted(
      candidates.values(),
      key=lambda state: _rank(
        state, survivors, removed_columns, full,
        exponent, targets, lift_cache,
        exact_rank,
      ),
    )
    beam = _balanced_beam(ordered, beam_width)
    globally_seen.update(state.novel for state in beam)
    for state in beam:
      decoder_tests += 1
      trial = [*survivors, *(
        Signal(f"relation_state_{number}", column, 0, "relation_cell_output")
        for number, column in enumerate(state.novel)
      )]
      solved = solve_modular_affine_weights(exponent, trial)
      if solved is None:
        continue
      offset, weights = solved
      updated = [
        Signal(signal.name, signal.column, weight, signal.kind,
               signal.inputs, signal.phases)
        for signal, weight in zip(trial, weights)
      ]
      verify(exponent, offset, updated)
      combined = _compose(state, survivors, cells_by_code, rows)
      hit = {
        "layer": layer,
        "removed_indices": list(removed),
        "removed_names": [source[index].name for index in removed],
        "survivor_source_indices": survivor_indices,
        "steps": [asdict(step) for step in state.steps],
        "novel_state_count": len(state.novel),
        "novel_columns": list(state.novel),
        "offset": offset,
        "signals": [asdict(signal) for signal in updated],
        "combined_cell_qubo": combined,
        "radix_variables": 2 * (exponent - 1) + sum(
          signal.kind != "input" for signal in updated
        ),
      }
      break
    if hit is not None or timed_out or not beam:
      break

  elapsed = time.monotonic() - started
  best_lift = max((value[0] for value in lift_cache.values()), default=0)
  minimum_residual_at_best_lift = min(
    (residual for lift, residual in lift_cache.values() if lift == best_lift),
    default=None,
  )
  status = "sat" if hit is not None else (
    "timeout" if timeout and elapsed >= timeout else "exhausted"
  )
  return {
    "format": "cryptoqubo.dyadic-relation-cell-beam.v1",
    "status": status,
    "verified": hit is not None,
    "coefficient_policy": "unbounded feasibility first; composed after hit",
    "exponent": exponent,
    "modulus": 1 << exponent,
    "source_state_count": sum(signal.kind != "input" for signal in source),
    "removal_count": removal_count,
    "removal_index": removal_index,
    "closure_correct_removal_sets": len(removals),
    "depth": depth,
    "beam_width": beam_width,
    "available_unbounded_labeled_cells": labeled_cell_count,
    "functional_quotient_cells": len(all_cells),
    "library_size": len(cells),
    "maximum_novel": maximum_novel,
    "exact_staged_rank": exact_rank,
    "generated_successors": generated,
    "streaming_prunes": streaming_prunes,
    "decoder_tests": decoder_tests,
    "lift_scores_cached": len(lift_cache),
    "best_2adic_lift_bits": best_lift,
    "minimum_residual_weight_at_best_lift": minimum_residual_at_best_lift,
    "final_beam_size": len(beam),
    "seconds": elapsed,
    "result": hit,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--exponent", type=int, required=True)
  parser.add_argument("--removal-count", type=int, required=True)
  parser.add_argument("--removal-index", type=int, required=True)
  parser.add_argument("--depth", type=int, default=3)
  parser.add_argument("--beam-width", type=int, default=64)
  parser.add_argument("--library-size", type=int, default=1024,
                      help="0 uses the complete unbounded library")
  parser.add_argument("--maximum-novel", type=int, default=0)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--exact-rank", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(
    args.exponent, args.removal_count, args.removal_index,
    args.depth, args.beam_width, args.library_size,
    args.maximum_novel, args.timeout,
    args.exact_rank,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "exponent", "removal_count", "removal_index", "status", "verified",
    "generated_successors", "decoder_tests", "seconds",
  )}))


if __name__ == "__main__":
  main()
