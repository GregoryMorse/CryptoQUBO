#!/usr/bin/env python3
"""Exact neutral-root, three-level relation-cell Hensel search.

The first cell is invisible at the current quotient obstruction.  The second
cell must consume a root state and improve the exact represented-bit depth.
The third cell must consume a state newly produced by the second cell.  Every
surviving exposed-state union is decided by the exact modular solver and every
SAT result is independently reconstructed and exhaustively verified.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys
import time
import hashlib


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.relation_cell_catalog import unbounded_vector_relation_cells  # noqa: E402
from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient  # noqa: E402
from scripts.derive_dyadic_compact_state_lift import solve_modular_affine_weights  # noqa: E402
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
    root_shard_count: int,
    root_shard_index: int,
    timeout: float,
    second_shard_count: int = 1,
    second_shard_index: int = 0,
    third_input_shard_count: int = 1,
    third_input_shard_index: int = 0,
) -> dict:
  started = time.monotonic()
  source, survivors, removed, base, target_syndrome, full = _compile_case(
    exponent, removal_count, removal_index,
  )
  rows = 1 << (exponent - 1)
  target = tuple(pow(1 + 2 * row, -1, 1 << exponent)
                 for row in range(rows))
  cells = _functional_quotient(unbounded_vector_relation_cells())
  cells_by_code = {cell.code: cell for cell in cells}
  applications = _generate_applications(survivors, rows, full, cells)
  base_columns = _matrix_columns(base)
  base_bits, obstruction = _target_obstruction(base, target)
  direct_columns = tuple(sorted({
    column for application in applications for column in application.novel
  }))
  signatures = {
    column: _parity_signature(base, base_columns, column)
    for column in direct_columns
  }
  roots = tuple(
    (index, application)
    for index, application in enumerate(applications)
    if all(signatures[column] == 0 for column in application.novel)
  )
  roots = tuple(
    item for ordinal, item in enumerate(roots)
    if ordinal % root_shard_count == root_shard_index
  )

  generated_second = 0
  exact_second = 0
  second_by_union: dict[tuple[int, ...], tuple[BeamState, tuple[int, ...], int]] = {}
  timed_out = False
  best_bits = base_bits
  for _root_index, root in roots:
    seed = BeamState(root.novel, (root.step,))
    for successor in _successors(
        seed, survivors, cells, rows, maximum_novel,
    ):
      generated_second += 1
      if generated_second % 1024 == 0 and timeout and (
          time.monotonic() - started >= timeout
      ):
        timed_out = True
        break
      second_inputs = successor.steps[-1].input_columns
      if not any(column in root.novel for column in second_inputs):
        continue
      union = successor.novel
      if union in second_by_union:
        continue
      added = tuple(column for column in union if column not in root.novel)
      if not added or obstruction not in _span(tuple(
          signatures.get(column) or _parity_signature(
            base, base_columns, column,
          ) for column in added
      )):
        continue
      exact_second += 1
      lift, _weights = _extension_solution(base, target_syndrome, union)
      best_bits = max(best_bits, lift)
      if lift <= base_bits or len(union) >= maximum_novel:
        continue
      second_by_union[union] = (successor, added, lift)
    if timed_out:
      break

  generated_third = 0
  exact_third = 0
  tested_final: set[tuple[int, ...]] = set()
  hit = None
  best_candidate = None
  if not timed_out:
    ordered_second = sorted(
      second_by_union.values(), key=lambda item: (-item[2], item[0].novel),
    )
    ordered_second = [
      item for ordinal, item in enumerate(ordered_second)
      if ordinal % second_shard_count == second_shard_index
    ]
    for state, second_added, _lift in ordered_second:
      for successor in _successors(
          state, survivors, cells, rows, maximum_novel,
          third_input_shard_count, third_input_shard_index,
      ):
        generated_third += 1
        if generated_third % 256 == 0 and timeout and (
            time.monotonic() - started >= timeout
        ):
          timed_out = True
          break
        if not any(
            column in second_added
            for column in successor.steps[-1].input_columns
        ):
          continue
        union = successor.novel
        if union in tested_final:
          continue
        tested_final.add(union)
        exact_third += 1
        lift, weights = _extension_solution(base, target_syndrome, union)
        if lift > best_bits:
          best_bits = lift
          matrix = tuple(
            (*row, *((column >> row_index) & 1 for column in union))
            for row_index, row in enumerate(base.matrix)
          )
          residual = None
          try:
            enlarged = compile_full_rank_power_two_quotient(
              matrix, base.modulus,
            )
            syndrome = enlarged.syndrome(target)
            obstruction_rows = [
              row for row, value in enumerate(syndrome)
              if (value >> lift) & 1
            ]
            packed = sum(1 << row for row in obstruction_rows)
            residual = {
              "represented_bits": enlarged.represented_bits(target),
              "syndrome": list(syndrome),
              "obstruction_rows": obstruction_rows,
              "obstruction_weight": len(obstruction_rows),
              "obstruction_sha256": hashlib.sha256(
                packed.to_bytes((len(target) + 7) // 8, "little")
              ).hexdigest(),
            }
          except ValueError:
            residual = {"full_rank_compilation": False}
          best_candidate = {
            "represented_bits": lift,
            "novel_columns": list(union),
            "steps": [asdict(step) for step in successor.steps],
            "residual": residual,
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
          raise AssertionError("three-level quotient hit failed refit")
        offset, decoder_weights = solved
        updated = [
          Signal(signal.name, signal.column, weight, signal.kind,
                 signal.inputs, signal.phases)
          for signal, weight in zip(trial, decoder_weights)
        ]
        verify(exponent, offset, updated)
        hit = {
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

  return {
    "format": "cryptoqubo.dyadic-three-level-neutral-hensel.v1",
    "status": "sat" if hit is not None else (
      "timeout" if timed_out else "exhausted"
    ),
    "verified": hit is not None,
    "scope": (
      "neutral direct root; quotient-advancing second cell consuming root; "
      "third cell consuming a newly exposed second-stage state"
    ),
    "exponent": exponent,
    "removal_count": removal_count,
    "removal_index": removal_index,
    "maximum_novel": maximum_novel,
    "root_shard_count": root_shard_count,
    "root_shard_index": root_shard_index,
    "selected_roots": len(roots),
    "generated_second": generated_second,
    "exact_second": exact_second,
    "retained_second": len(second_by_union),
    "second_shard_count": second_shard_count,
    "second_shard_index": second_shard_index,
    "selected_second": sum(
      ordinal % second_shard_count == second_shard_index
      for ordinal in range(len(second_by_union))
    ),
    "third_input_shard_count": third_input_shard_count,
    "third_input_shard_index": third_input_shard_index,
    "generated_third": generated_third,
    "exact_third": exact_third,
    "base_represented_bits": base_bits,
    "best_represented_bits": best_bits,
    "best_candidate": best_candidate,
    "seconds": time.monotonic() - started,
    "result": hit,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--exponent", type=int, required=True)
  parser.add_argument("--removal-count", type=int, required=True)
  parser.add_argument("--removal-index", type=int, required=True)
  parser.add_argument("--maximum-novel", type=int, required=True)
  parser.add_argument("--root-shard-count", type=int, default=1)
  parser.add_argument("--root-shard-index", type=int, default=0)
  parser.add_argument("--second-shard-count", type=int, default=1)
  parser.add_argument("--second-shard-index", type=int, default=0)
  parser.add_argument("--third-input-shard-count", type=int, default=1)
  parser.add_argument("--third-input-shard-index", type=int, default=0)
  parser.add_argument("--timeout", type=float, default=600.0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(
    args.exponent, args.removal_count, args.removal_index,
    args.maximum_novel, args.root_shard_count, args.root_shard_index,
    args.timeout, args.second_shard_count, args.second_shard_index,
    args.third_input_shard_count, args.third_input_shard_index,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "root_shard_index", "selected_roots",
    "generated_second", "retained_second", "generated_third",
    "exact_third", "best_represented_bits", "seconds",
  )}))


if __name__ == "__main__":
  main()
