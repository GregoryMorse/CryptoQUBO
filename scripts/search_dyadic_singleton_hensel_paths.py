#!/usr/bin/env python3
"""Search exact high-valuation singleton-cell paths in a dyadic quotient.

For a dependency-closed cut, compile the surviving affine decoder as an exact
quotient module over ``Z/(2**r)``.  At each unresolved 2-adic bit, retain only
zero-auxiliary relation-cell states whose quotient syndrome is *exactly* that
obstruction.  Adding such a state with weight ``2**b`` preserves every lower
bit and lifts the decoder by at least one bit.  Recompile and repeat.

This is a finite constructive architecture, not a beam: within the direct
singleton-cell alphabet it exhausts every ordered high-valuation Hensel path
up to the requested depth.  It does not claim to cover cancellations between
two states introduced at the same 2-adic level.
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

from sat_qubo.modular_qubo import (  # noqa: E402
  compile_full_rank_power_two_quotient,
)
from sat_qubo.relation_cell_catalog import (  # noqa: E402
  unbounded_vector_relation_cells,
)
from scripts.derive_dyadic_compact_state_lift import (  # noqa: E402
  solve_modular_affine_weights,
)
from scripts.derive_dyadic_quadratic_gate_lift import Signal, verify  # noqa: E402
from scripts.search_dyadic_quotient_module_cells import (  # noqa: E402
  _column_values, _compile_case, _generate_applications, _pack_parity,
)
from scripts.search_dyadic_relation_cell_beam import (  # noqa: E402
  _compose, _functional_quotient,
)


def search(
    exponent: int,
    removal_count: int,
    removal_index: int,
    maximum_depth: int,
    maximum_step_width: int,
    library_size: int,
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
  singleton_by_column = {
    application.novel[0]: application
    for application in applications if len(application.novel) == 1
  }
  singleton_columns = tuple(sorted(singleton_by_column))
  cells_by_code = {cell.code: cell for cell in all_cells}

  nodes = 0
  quotient_compilations = 0
  matches_by_depth = [0] * maximum_depth
  pair_matches_by_depth = [0] * maximum_depth
  best_bits = base.represented_bits(target)
  best_path: tuple[int, ...] = ()
  hit = None
  timed_out = False

  def visit(path: tuple[int, ...]) -> None:
    nonlocal nodes, quotient_compilations, best_bits, best_path, hit, timed_out
    if hit is not None or timed_out:
      return
    if timeout and time.monotonic() - started >= timeout:
      timed_out = True
      return
    nodes += 1
    matrix = tuple(
      (*row, *((column >> row_index) & 1 for column in path))
      for row_index, row in enumerate(base.matrix)
    )
    try:
      quotient = compile_full_rank_power_two_quotient(matrix, base.modulus)
    except ValueError:
      # Every accepted step has a nonzero quotient syndrome at the current
      # bit, so this should be unreachable.  Keep it a safe branch rejection.
      return
    quotient_compilations += 1
    represented = quotient.represented_bits(target)
    if represented > best_bits:
      best_bits = represented
      best_path = path
    if represented == exponent:
      trial = [*survivors, *(
        Signal(f"hensel_state_{number}", column, 0,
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
      steps = tuple(singleton_by_column[column].step for column in path)
      state = type("State", (), {"novel": path, "steps": steps})()
      hit = {
        "removed_indices": list(removed),
        "removed_names": [source[index].name for index in removed],
        "path_columns": list(path),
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
    if len(path) >= maximum_depth:
      return
    syndrome = quotient.syndrome(target)
    obstruction = _pack_parity(value >> represented for value in syndrome)
    available_signatures = {}
    singleton_matches = []
    for column in singleton_columns:
      if column in path:
        continue
      signature = quotient.syndrome(_column_values(column, rows))
      packed = _pack_parity(signature)
      available_signatures[column] = packed
      if packed == obstruction:
        singleton_matches.append(column)
    for column in singleton_matches:
      matches_by_depth[len(path)] += 1
      visit((*path, column))
      if hit is not None or timed_out:
        return
    if maximum_step_width < 2 or len(path) + 2 > maximum_depth:
      return
    by_signature: dict[int, list[int]] = {}
    for column, signature in available_signatures.items():
      # A zero-syndrome state has no action at this valuation and can be
      # postponed to a later stage without loss in this ordered architecture.
      if signature:
        by_signature.setdefault(signature, []).append(column)
    seen_pairs = set()
    for first, first_signature in available_signatures.items():
      if not first_signature:
        continue
      for second in by_signature.get(obstruction ^ first_signature, ()):
        if first >= second:
          continue
        pair = (first, second)
        if pair in seen_pairs:
          continue
        seen_pairs.add(pair)
        pair_matches_by_depth[len(path)] += 1
        visit((*path, *pair))
        if hit is not None or timed_out:
          return

  visit(())
  status = "sat" if hit is not None else (
    "timeout" if timed_out else "exhausted"
  )
  return {
    "format": "cryptoqubo.dyadic-singleton-hensel-paths.v1",
    "status": status,
    "verified": hit is not None,
    "scope": (
      "complete ordered high-valuation paths over directly exposed "
      "singleton outputs of the selected 3-input/2-output cell library"
    ),
    "exponent": exponent,
    "modulus": 1 << exponent,
    "removal_count": removal_count,
    "removal_index": removal_index,
    "removed_indices": list(removed),
    "maximum_depth": maximum_depth,
    "maximum_step_width": maximum_step_width,
    "available_relation_cells": len(all_cells),
    "used_relation_cells": len(cells),
    "singleton_applications": len(singleton_columns),
    "nodes": nodes,
    "quotient_compilations": quotient_compilations,
    "matches_by_depth": matches_by_depth,
    "pair_matches_by_depth": pair_matches_by_depth,
    "base_represented_bits": base.represented_bits(target),
    "best_represented_bits": best_bits,
    "best_path_columns": list(best_path),
    "seconds": time.monotonic() - started,
    "result": hit,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--exponent", type=int, required=True)
  parser.add_argument("--removal-count", type=int, required=True)
  parser.add_argument("--removal-index", type=int, required=True)
  parser.add_argument("--maximum-depth", type=int, required=True)
  parser.add_argument("--maximum-step-width", type=int, choices=(1, 2),
                      default=1)
  parser.add_argument("--library-size", type=int, default=0)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(
    args.exponent, args.removal_count, args.removal_index,
    args.maximum_depth, args.maximum_step_width,
    args.library_size, args.timeout,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "exponent", "removal_index", "status", "verified", "nodes",
    "matches_by_depth", "best_represented_bits", "seconds",
  )}))


if __name__ == "__main__":
  main()
