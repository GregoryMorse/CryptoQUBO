#!/usr/bin/env python3
"""Search quotient-feasible state columns before relation-cell covering.

The relation-cell application search can reject a useful decoder merely
because no one or two cells expose its whole state set.  This program reverses
that order.  It searches exact high-valuation Hensel paths over every truth
column exposed anywhere in the complete direct relation-cell catalog.  On a
full modular decoder, it then solves the finite set-cover problem using only
applications whose exposed outputs stay inside the selected state set.

The current architecture adds one state at each 2-adic level.  Same-valuation
two-state cancellation is a separate, strictly larger search.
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
from scripts.search_dyadic_application_hensel_paths import (  # noqa: E402
  _matrix_columns, _parity_signature, _target_obstruction,
)
from scripts.search_dyadic_quotient_module_cells import (  # noqa: E402
  CellApplication, _compile_case, _generate_applications,
)
from scripts.search_dyadic_relation_cell_beam import (  # noqa: E402
  _compose, _functional_quotient,
)


def _minimum_application_cover(
    desired: tuple[int, ...],
    applications: tuple[CellApplication, ...],
    maximum_cells: int,
) -> tuple[int, ...] | None:
  """Return a minimum cell cover that introduces no state outside desired."""
  position = {column: bit for bit, column in enumerate(desired)}
  full = (1 << len(desired)) - 1
  choices = []
  for index, application in enumerate(applications):
    if any(column not in position for column in application.novel):
      continue
    mask = sum(1 << position[column] for column in application.novel)
    if mask:
      choices.append((index, mask))
  best_for_mask: dict[int, tuple[int, ...]] = {0: ()}
  for _depth in range(maximum_cells):
    updated = dict(best_for_mask)
    for covered, path in best_for_mask.items():
      for index, mask in choices:
        combined = covered | mask
        candidate = (*path, index)
        incumbent = updated.get(combined)
        if incumbent is None or len(candidate) < len(incumbent):
          updated[combined] = candidate
    best_for_mask = updated
    if full in best_for_mask:
      return best_for_mask[full]
  return None


def search(
    exponent: int,
    removal_count: int,
    removal_index: int,
    maximum_states: int,
    maximum_step_width: int,
    step_pattern: tuple[int, ...],
    pair_shard_count: int,
    pair_shard_index: int,
    maximum_cover_cells: int,
    library_size: int,
    maximum_decoder_hits: int,
    timeout: float,
) -> dict:
  started = time.monotonic()
  source, survivors, removed, base, _target_syndrome, full = _compile_case(
    exponent, removal_count, removal_index,
  )
  rows = 1 << (exponent - 1)
  target = tuple(pow(1 + 2 * row, -1, 1 << exponent)
                 for row in range(rows))
  all_cells = _functional_quotient(unbounded_vector_relation_cells())
  cells = all_cells[:library_size] if library_size else all_cells
  applications = _generate_applications(survivors, rows, full, cells)
  candidate_columns = tuple(sorted({
    column for application in applications for column in application.novel
  }))
  cells_by_code = {cell.code: cell for cell in all_cells}

  nodes = 0
  matches_by_depth = [0] * maximum_states
  pair_matches_by_depth = [0] * maximum_states
  best_bits = base.represented_bits(target)
  best_path: tuple[int, ...] = ()
  decoder_hits = 0
  uncoverable_decoders = 0
  hit = None
  timed_out = False
  visited_sets: set[tuple[frozenset[int], int]] = set()

  def path_lift(path: tuple[int, ...]) -> int:
    matrix = tuple(
      (*row, *((column >> row_index) & 1 for column in path))
      for row_index, row in enumerate(base.matrix)
    )
    try:
      quotient = compile_full_rank_power_two_quotient(matrix, base.modulus)
    except ValueError:
      return -1
    return quotient.represented_bits(target)

  def visit(path: tuple[int, ...], stage: int = 0) -> None:
    nonlocal nodes, best_bits, best_path, decoder_hits
    nonlocal uncoverable_decoders, hit, timed_out
    if hit is not None or timed_out:
      return
    if timeout and time.monotonic() - started >= timeout:
      timed_out = True
      return
    state_key = (frozenset(path), stage)
    if state_key in visited_sets:
      return
    visited_sets.add(state_key)
    nodes += 1
    matrix = tuple(
      (*row, *((column >> row_index) & 1 for column in path))
      for row_index, row in enumerate(base.matrix)
    )
    try:
      quotient = compile_full_rank_power_two_quotient(matrix, base.modulus)
    except ValueError:
      return
    represented, obstruction = _target_obstruction(quotient, target)
    if represented > best_bits:
      best_bits = represented
      best_path = path
    if represented == exponent:
      decoder_hits += 1
      cover = _minimum_application_cover(
        tuple(sorted(path)), applications, maximum_cover_cells,
      )
      if cover is None:
        uncoverable_decoders += 1
        if maximum_decoder_hits and decoder_hits >= maximum_decoder_hits:
          timed_out = True
        return
      trial = [*survivors, *(
        Signal(f"column_state_{number}", column, 0,
               "relation_cell_output")
        for number, column in enumerate(path)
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
      steps = tuple(applications[index].step for index in cover)
      state = type("State", (), {
        "novel": tuple(sorted(path)), "steps": steps,
      })()
      hit = {
        "removed_indices": list(removed),
        "removed_names": [source[index].name for index in removed],
        "path_columns": list(path),
        "cover_application_indices": list(cover),
        "steps": [asdict(step) for step in steps],
        "offset": offset,
        "signals": [asdict(signal) for signal in updated],
        "combined_cell_qubo": _compose(
          state, survivors, cells_by_code, rows,
        ),
        "radix_variables": 2 * (exponent - 1)
        + sum(signal.kind != "input" for signal in updated),
      }
      return
    if len(path) >= maximum_states:
      return
    quotient_columns = _matrix_columns(quotient)
    existing = set(path)
    signatures = {}
    singleton_matches = []
    for column in candidate_columns:
      if column in existing:
        continue
      signature = _parity_signature(quotient, quotient_columns, column)
      signatures[column] = signature
      if signature == obstruction:
        singleton_matches.append(column)
    allowed_widths = (
      (step_pattern[stage],) if stage < len(step_pattern) else ()
    ) if step_pattern else tuple(range(1, maximum_step_width + 1))
    if 1 in allowed_widths:
      for column in singleton_matches:
        matches_by_depth[len(path)] += 1
        visit((*path, column), stage + 1)
        if hit is not None or timed_out:
          return
    if 2 not in allowed_widths or len(path) + 2 > maximum_states:
      return
    by_signature: dict[int, list[int]] = {}
    for column, signature in signatures.items():
      if signature:
        by_signature.setdefault(signature, []).append(column)
    pairs = []
    for first, first_signature in signatures.items():
      if not first_signature:
        continue
      for second in by_signature.get(obstruction ^ first_signature, ()):
        if first >= second:
          continue
        pairs.append((first, second))
    pairs = [
      pair for index, pair in enumerate(sorted(pairs))
      if index % pair_shard_count == pair_shard_index
    ]
    pair_matches_by_depth[len(path)] += len(pairs)
    # The lift is exact and cheap compared with expanding another 17k-column
    # level.  Highest-lifting pairs are therefore explored first without
    # changing the finite search scope.
    ranked_pairs = sorted(
      ((path_lift((*path, *pair)), pair) for pair in pairs),
      key=lambda item: (-item[0], item[1]),
    )
    for _lift, pair in ranked_pairs:
      visit((*path, *pair), stage + 1)
      if hit is not None or timed_out:
        return

  visit(())
  status = "sat" if hit is not None else (
    "timeout" if timed_out and not (
      maximum_decoder_hits and decoder_hits >= maximum_decoder_hits
    ) else (
      "bounded" if maximum_decoder_hits and decoder_hits >= maximum_decoder_hits
      else "exhausted"
    )
  )
  return {
    "format": "cryptoqubo.dyadic-column-hensel-paths.v1",
    "status": status,
    "verified": hit is not None,
    "scope": (
      "complete one-state-per-valuation paths over every truth column "
      "exposed by the direct relation-cell application library"
    ),
    "exponent": exponent,
    "removal_count": removal_count,
    "removal_index": removal_index,
    "removed_indices": list(removed),
    "maximum_states": maximum_states,
    "maximum_step_width": maximum_step_width,
    "step_pattern": list(step_pattern),
    "pair_shard_count": pair_shard_count,
    "pair_shard_index": pair_shard_index,
    "maximum_cover_cells": maximum_cover_cells,
    "applications": len(applications),
    "candidate_columns": len(candidate_columns),
    "nodes": nodes,
    "matches_by_depth": matches_by_depth,
    "pair_matches_by_depth": pair_matches_by_depth,
    "base_represented_bits": base.represented_bits(target),
    "best_represented_bits": best_bits,
    "best_path_columns": list(best_path),
    "decoder_hits": decoder_hits,
    "uncoverable_decoders": uncoverable_decoders,
    "maximum_decoder_hits": maximum_decoder_hits,
    "seconds": time.monotonic() - started,
    "result": hit,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--exponent", type=int, required=True)
  parser.add_argument("--removal-count", type=int, required=True)
  parser.add_argument("--removal-index", type=int, required=True)
  parser.add_argument("--maximum-states", type=int, required=True)
  parser.add_argument("--maximum-step-width", type=int, choices=(1, 2),
                      default=1)
  parser.add_argument("--step-pattern", default="",
                      help="optional comma-separated widths, e.g. 1,2 or 2,1")
  parser.add_argument("--pair-shard-count", type=int, default=1)
  parser.add_argument("--pair-shard-index", type=int, default=0)
  parser.add_argument("--maximum-cover-cells", type=int, default=3)
  parser.add_argument("--library-size", type=int, default=0)
  parser.add_argument("--maximum-decoder-hits", type=int, default=0)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  step_pattern = tuple(
    int(value) for value in args.step_pattern.split(",") if value
  )
  if any(value not in (1, 2) for value in step_pattern):
    parser.error("step-pattern widths must be one or two")
  if args.pair_shard_count < 1 or not (
      0 <= args.pair_shard_index < args.pair_shard_count
  ):
    parser.error("invalid pair shard")
  payload = search(
    args.exponent, args.removal_count, args.removal_index,
    args.maximum_states, args.maximum_step_width,
    step_pattern, args.pair_shard_count, args.pair_shard_index,
    args.maximum_cover_cells, args.library_size,
    args.maximum_decoder_hits, args.timeout,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "exponent", "removal_index", "status", "verified", "nodes",
    "matches_by_depth", "best_represented_bits", "decoder_hits",
    "uncoverable_decoders", "seconds",
  )}))


if __name__ == "__main__":
  main()
