#!/usr/bin/env python3
"""Exact quotient-guided two-level relation-cell DAG search.

Direct relation-cell outputs are insufficient for the audited r=10 cut.  This
search admits the next architecture: a first direct cell exposes one or two
states, and a second cell may read those states together with survivors.  Root
and nested steps are filtered by their exact current 2-adic obstruction; every
surviving state union is then tested in the full modular quotient and verified
after composition.  Root sharding is deterministic.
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
  _compile_case, _extension_solution, _generate_applications, _span,
)
from scripts.search_dyadic_relation_cell_beam import (  # noqa: E402
  BeamState, _compose, _functional_quotient, _successors,
)


def search(
    exponent: int,
    removal_count: int,
    removal_index: int,
    maximum_novel: int,
    library_size: int,
    root_shard_count: int,
    root_shard_index: int,
    timeout: float,
    root_mode: str = "active",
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
  cells_by_code = {cell.code: cell for cell in all_cells}
  applications = _generate_applications(survivors, rows, full, cells)
  base_columns = _matrix_columns(base)
  base_bits, base_obstruction = _target_obstruction(base, target)
  direct_columns = tuple(sorted({
    column for application in applications for column in application.novel
  }))
  base_signatures = {
    column: _parity_signature(base, base_columns, column)
    for column in direct_columns
  }
  roots = []
  for index, application in enumerate(applications):
    signatures = tuple(
      base_signatures[column] for column in application.novel
    )
    active = base_obstruction in _span(signatures)
    neutral_zero = all(signature == 0 for signature in signatures)
    if root_mode == "active" and not active:
      continue
    if root_mode == "neutral-zero" and not neutral_zero:
      continue
    lift, _weights = _extension_solution(
      base, target_syndrome, application.novel,
    )
    roots.append((lift, index))
  roots.sort(key=lambda item: (-item[0], len(applications[item[1]].novel),
                               item[1]))
  selected_roots = tuple(
    item for ordinal, item in enumerate(roots)
    if ordinal % root_shard_count == root_shard_index
  )

  generated = 0
  obstruction_compatible = 0
  exact_tests = 0
  best_bits = base_bits
  best = None
  tested_unions = set()
  hit = None
  timed_out = False
  for root_lift, root_index in selected_roots:
    if timeout and time.monotonic() - started >= timeout:
      timed_out = True
      break
    root = applications[root_index]
    if root_mode == "neutral-zero":
      # These roots deliberately vanish at the current mod-2 obstruction.
      # Adding them makes the enlarged matrix rank-deficient modulo two, so
      # retain the original compiled quotient for the sound first-obstruction
      # filter and use the general exact solver for every surviving union.
      quotient = base
      represented, obstruction = base_bits, base_obstruction
    else:
      matrix = tuple(
        (*row, *((column >> row_index) & 1 for column in root.novel))
        for row_index, row in enumerate(base.matrix)
      )
      try:
        quotient = compile_full_rank_power_two_quotient(matrix, base.modulus)
      except ValueError:
        continue
      represented, obstruction = _target_obstruction(quotient, target)
      if represented == exponent:
        continue
    quotient_columns = _matrix_columns(quotient)
    signature_cache = {}
    seed = BeamState(root.novel, (root.step,))
    for successor in _successors(
        seed, survivors, cells, rows, maximum_novel,
    ):
      generated += 1
      if generated % 256 == 0 and timeout and (
          time.monotonic() - started >= timeout
      ):
        timed_out = True
        break
      union = successor.novel
      if root_mode == "neutral-zero" and not any(
          column in root.novel
          for column in successor.steps[-1].input_columns
      ):
        # A decoder-neutral root is useful only when the nested cell reads it;
        # otherwise this is a previously exhausted flat/direct union.
        continue
      if union in tested_unions:
        continue
      added = tuple(column for column in union if column not in root.novel)
      if not added:
        continue
      signatures = []
      for column in added:
        signature = signature_cache.get(column)
        if signature is None:
          signature = _parity_signature(
            quotient, quotient_columns, column,
          )
          signature_cache[column] = signature
        signatures.append(signature)
      if obstruction not in _span(tuple(signatures)):
        continue
      obstruction_compatible += 1
      tested_unions.add(union)
      exact_tests += 1
      lift, weights = _extension_solution(base, target_syndrome, union)
      if lift > best_bits:
        best_bits = lift
        best = {
          "root_index": root_index,
          "root_lift": root_lift,
          "novel_columns": list(union),
          "represented_bits": lift,
        }
      if weights is None:
        continue
      trial = [*survivors, *(
        Signal(f"nested_state_{number}", column, 0,
               "relation_cell_output")
        for number, column in enumerate(union)
      )]
      solved = solve_modular_affine_weights(exponent, trial)
      if solved is None:
        raise AssertionError("nested quotient hit failed independent solve")
      offset, decoder_weights = solved
      updated = [
        Signal(signal.name, signal.column, weight, signal.kind,
               signal.inputs, signal.phases)
        for signal, weight in zip(trial, decoder_weights)
      ]
      verify(exponent, offset, updated)
      hit = {
        "root_index": root_index,
        "removed_indices": list(removed),
        "removed_names": [source[index].name for index in removed],
        "novel_columns": list(union),
        "steps": [asdict(step) for step in successor.steps],
        "offset": offset,
        "signals": [asdict(signal) for signal in updated],
        "combined_cell_qubo": _compose(
          successor, survivors, cells_by_code, rows,
        ),
        "radix_variables": 2 * (exponent - 1)
        + sum(signal.kind != "input" for signal in updated),
      }
      break
    if hit is not None or timed_out:
      break

  status = "sat" if hit is not None else (
    "timeout" if timed_out else "exhausted"
  )
  return {
    "format": "cryptoqubo.dyadic-nested-application-hensel.v1",
    "status": status,
    "verified": hit is not None,
    "scope": (
      "two-level DAGs with a direct first relation cell and one nested "
      "second relation cell; root mode " + root_mode
    ),
    "exponent": exponent,
    "removal_count": removal_count,
    "removal_index": removal_index,
    "removed_indices": list(removed),
    "maximum_novel": maximum_novel,
    "available_relation_cells": len(all_cells),
    "used_relation_cells": len(cells),
    "root_candidates": len(roots),
    "root_shard_count": root_shard_count,
    "root_shard_index": root_shard_index,
    "root_mode": root_mode,
    "selected_roots": len(selected_roots),
    "generated_successors": generated,
    "obstruction_compatible": obstruction_compatible,
    "exact_module_tests": exact_tests,
    "unique_tested_unions": len(tested_unions),
    "base_represented_bits": base_bits,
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
  parser.add_argument("--root-shard-count", type=int, default=1)
  parser.add_argument("--root-shard-index", type=int, default=0)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument(
    "--root-mode", choices=("active", "neutral-zero"), default="active",
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if args.root_shard_count < 1 or not (
      0 <= args.root_shard_index < args.root_shard_count
  ):
    parser.error("invalid root shard")
  payload = search(
    args.exponent, args.removal_count, args.removal_index,
    args.maximum_novel, args.library_size,
    args.root_shard_count, args.root_shard_index, args.timeout,
    args.root_mode,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "exponent", "removal_index", "root_shard_index", "status", "verified",
    "selected_roots", "generated_successors", "obstruction_compatible",
    "exact_module_tests", "best_represented_bits", "seconds",
  )}))


if __name__ == "__main__":
  main()
