#!/usr/bin/env python3
"""Exact rank-deficient three-column dyadic quotient search.

Rank-three parity signatures have a unique coefficient vector modulo two, so
the Hensel partition searches cover them.  A rank-deficient triple can carry a
nontrivial low-bit kernel: coefficients may cancel modulo two and expose a
higher 2-adic divided difference.  This program enumerates every such triple
whose parity span contains the target obstruction and tests it with the full
Howell solver.  Deterministic sharding is exact and overlap-free.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import asdict
import itertools
import json
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.relation_cell_catalog import unbounded_vector_relation_cells  # noqa: E402
from scripts.derive_dyadic_compact_state_lift import (  # noqa: E402
  solve_modular_affine_weights,
)
from scripts.derive_dyadic_quadratic_gate_lift import Signal, verify  # noqa: E402
from scripts.search_dyadic_application_hensel_paths import (  # noqa: E402
  _matrix_columns, _parity_signature, _target_obstruction,
)
from scripts.search_dyadic_column_hensel_paths import (  # noqa: E402
  _minimum_application_cover,
)
from scripts.search_dyadic_quotient_module_cells import (  # noqa: E402
  _compile_case, _extension_solution, _generate_applications,
)
from scripts.search_dyadic_relation_cell_beam import (  # noqa: E402
  _compose, _functional_quotient,
)


def _dependent_signature_classes(
    groups: dict[int, tuple[int, ...]], obstruction: int,
) -> tuple[tuple[int, int, int], ...]:
  keys = sorted(groups)
  key_set = set(keys)
  classes = set()
  for first_index, first in enumerate(keys):
    for second in keys[first_index:]:
      span = {0, first, second, first ^ second}
      if obstruction not in span:
        continue
      for third in span:
        if third >= second and third in key_set:
          classes.add((first, second, third))
  return tuple(sorted(classes))


def _class_triples(
    signature_class: tuple[int, int, int],
    groups: dict[int, tuple[int, ...]],
):
  first_signature, second_signature, third_signature = signature_class
  first = groups[first_signature]
  second = groups[second_signature]
  third = groups[third_signature]
  if first_signature == second_signature == third_signature:
    yield from itertools.combinations(first, 3)
  elif first_signature == second_signature:
    for pair in itertools.combinations(first, 2):
      for last in third:
        yield (*pair, last)
  elif second_signature == third_signature:
    for initial in first:
      for pair in itertools.combinations(second, 2):
        yield (initial, *pair)
  else:
    yield from itertools.product(first, second, third)


def search(
    exponent: int,
    removal_count: int,
    removal_index: int,
    maximum_cover_cells: int,
    library_size: int,
    shard_count: int,
    shard_index: int,
    start_ordinal: int,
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
  candidate_columns = tuple(sorted({
    column for application in applications for column in application.novel
  }))
  cells_by_code = {cell.code: cell for cell in all_cells}
  base_columns = _matrix_columns(base)
  represented, obstruction = _target_obstruction(base, target)
  grouped: dict[int, list[int]] = defaultdict(list)
  for column in candidate_columns:
    grouped[_parity_signature(base, base_columns, column)].append(column)
  groups = {key: tuple(values) for key, values in grouped.items()}
  signature_classes = _dependent_signature_classes(groups, obstruction)

  global_triples = 0
  tested = 0
  decoder_hits = 0
  uncoverable = 0
  best_bits = represented
  best_triple = None
  hit = None
  timed_out = False
  for signature_class in signature_classes:
    for triple in _class_triples(signature_class, groups):
      ordinal = global_triples
      global_triples += 1
      if ordinal < start_ordinal or ordinal % shard_count != shard_index:
        continue
      if timeout and time.monotonic() - started >= timeout:
        timed_out = True
        break
      tested += 1
      ordered = tuple(sorted(triple))
      lift, weights = _extension_solution(base, target_syndrome, ordered)
      if lift > best_bits:
        best_bits = lift
        best_triple = ordered
      if weights is None:
        continue
      decoder_hits += 1
      cover = _minimum_application_cover(
        ordered, applications, maximum_cover_cells,
      )
      if cover is None:
        uncoverable += 1
        continue
      trial = [*survivors, *(
        Signal(f"dependent_state_{number}", column, 0,
               "relation_cell_output")
        for number, column in enumerate(ordered)
      )]
      solved = solve_modular_affine_weights(exponent, trial)
      if solved is None:
        raise AssertionError("dependent triple failed independent solve")
      offset, decoder_weights = solved
      updated = [
        Signal(signal.name, signal.column, weight, signal.kind,
               signal.inputs, signal.phases)
        for signal, weight in zip(trial, decoder_weights)
      ]
      verify(exponent, offset, updated)
      steps = tuple(applications[index].step for index in cover)
      state = type("State", (), {"novel": ordered, "steps": steps})()
      hit = {
        "ordinal": ordinal,
        "signature_class": list(signature_class),
        "removed_indices": list(removed),
        "removed_names": [source[index].name for index in removed],
        "triple_columns": list(ordered),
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
      break
    if hit is not None or timed_out:
      break

  status = "sat" if hit is not None else (
    "timeout" if timed_out else "exhausted"
  )
  return {
    "format": "cryptoqubo.dyadic-column-dependent-triples.v1",
    "status": status,
    "verified": hit is not None,
    "scope": (
      "all mod-2-rank-deficient triples whose parity span contains the "
      "target obstruction, in the selected deterministic shard"
    ),
    "exponent": exponent,
    "removal_count": removal_count,
    "removal_index": removal_index,
    "removed_indices": list(removed),
    "candidate_columns": len(candidate_columns),
    "parity_signature_groups": len(groups),
    "dependent_signature_classes": len(signature_classes),
    "base_represented_bits": represented,
    "shard_count": shard_count,
    "shard_index": shard_index,
    "start_ordinal": start_ordinal,
    "global_triples_enumerated": global_triples,
    "tested_triples": tested,
    "best_represented_bits": best_bits,
    "best_triple": list(best_triple) if best_triple else None,
    "decoder_hits": decoder_hits,
    "uncoverable_decoders": uncoverable,
    "seconds": time.monotonic() - started,
    "result": hit,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--exponent", type=int, required=True)
  parser.add_argument("--removal-count", type=int, required=True)
  parser.add_argument("--removal-index", type=int, required=True)
  parser.add_argument("--maximum-cover-cells", type=int, default=3)
  parser.add_argument("--library-size", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--start-ordinal", type=int, default=0)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if args.shard_count < 1 or not 0 <= args.shard_index < args.shard_count:
    parser.error("invalid dependent-triple shard")
  payload = search(
    args.exponent, args.removal_count, args.removal_index,
    args.maximum_cover_cells, args.library_size,
    args.shard_count, args.shard_index, args.start_ordinal, args.timeout,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "exponent", "removal_index", "shard_index", "status", "verified",
    "tested_triples", "best_represented_bits", "decoder_hits", "seconds",
  )}))


if __name__ == "__main__":
  main()
