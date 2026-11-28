#!/usr/bin/env python3
"""Resynthesize dyadic inverse cuts with complete symmetric vector cells."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import heapq
import itertools
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.derive_dyadic_compact_state_lift import solve_modular_affine_weights
from scripts.derive_dyadic_quadratic_gate_lift import Signal, verify
from scripts.search_dyadic_majority_cut_rewrites import (
  _build_verified_source, _closure_correct_removals,
)
from scripts.search_dyadic_relation_cell_beam import BeamState, _rank
from scripts.search_dyadic_vector_cell_windows import _remap_survivors


def _catalog(input_count: int, output_count: int) -> tuple[dict, ...]:
  path = ROOT / "sat_qubo/data" / (
    f"qubo_symmetric_vector_cells_{input_count}x{output_count}_unbounded.json"
  )
  payload = json.loads(path.read_text(encoding="utf-8"))
  if payload.get("format") != "cryptoqubo.symmetric-vector-cell-census.v1":
    raise ValueError("unexpected symmetric vector-cell catalog")
  records = tuple(record for record in payload["records"]
                  if record["status"] == "sat")
  if any(not record.get("verified") for record in records):
    raise AssertionError("unverified symmetric vector-cell certificate")
  return records


def _weight_masks(columns: tuple[int, ...], full: int) -> tuple[int, ...]:
  masks = [full] + [0] * len(columns)
  for column in columns:
    complement = full ^ column
    updated = [0] * len(masks)
    for weight in range(len(masks)):
      updated[weight] |= masks[weight] & complement
      if weight:
        updated[weight] |= masks[weight - 1] & column
    masks = updated
  return tuple(masks)


def _output_columns(
    words: tuple[int, ...], masks: tuple[int, ...], output_count: int,
) -> tuple[int, ...]:
  return tuple(
    sum((masks[weight] if (word >> bit) & 1 else 0)
        for weight, word in enumerate(words))
    for bit in range(output_count)
  )


def search(
    exponent: int,
    removal_count: int,
    removal_index: int,
    input_count: int,
    output_count: int,
    retained_candidates: int,
    timeout: float,
    required_words: tuple[int, ...] = (),
) -> dict:
  exponent, _offset, source = _build_verified_source(exponent)
  removals = _closure_correct_removals(source, removal_count)
  removed = removals[removal_index]
  removed_columns = tuple(source[index].column for index in removed)
  survivors, survivor_source_indices = _remap_survivors(source, removed)
  rows = 1 << (exponent - 1)
  full = (1 << rows) - 1
  targets = tuple(pow(1 + 2 * row, -1, 1 << exponent) for row in range(rows))
  records = _catalog(input_count, output_count)
  if required_words:
    records = tuple(
      record for record in records
      if tuple(record["output_words_by_weight"]) == required_words
    )
    if not records:
      raise ValueError("required symmetric cell is absent from the catalog")
  available = tuple(signal.column for signal in survivors)
  existing = {}
  for index, column in enumerate(available):
    existing.setdefault(column, (index, 0))
    existing.setdefault(full ^ column, (index, 1))
  lift_cache = {}
  candidates = {}
  generated = 0
  streaming_prunes = 0
  started = time.monotonic()
  cap = max(8 * retained_candidates, retained_candidates)

  for selected in itertools.combinations(range(len(available)), input_count):
    raw = tuple(available[index] for index in selected)
    for phase_mask in range(1 << input_count):
      phased = tuple(
        column ^ (full if (phase_mask >> bit) & 1 else 0)
        for bit, column in enumerate(raw)
      )
      masks = _weight_masks(phased, full)
      for record in records:
        generated += 1
        words = tuple(record["output_words_by_weight"])
        outputs = _output_columns(words, masks, output_count)
        novel = []
        for column in outputs:
          if column in (0, full) or column in existing:
            continue
          representative = min(column, full ^ column)
          if representative not in novel:
            novel.append(representative)
        novel_tuple = tuple(sorted(novel))
        if not novel_tuple or len(novel_tuple) >= removal_count:
          continue
        candidates.setdefault(novel_tuple, {
          "record": record,
          "selected": selected,
          "phase_mask": phase_mask,
          "outputs": outputs,
        })
        if len(candidates) >= cap:
          kept = heapq.nsmallest(
            retained_candidates,
            candidates,
            key=lambda novel_key: _rank(
              BeamState(novel_key, ()), survivors, removed_columns, full,
              exponent, targets, lift_cache,
            ),
          )
          candidates = {key: candidates[key] for key in kept}
          streaming_prunes += 1
        if timeout and time.monotonic() - started >= timeout:
          break
      if timeout and time.monotonic() - started >= timeout:
        break
    if timeout and time.monotonic() - started >= timeout:
      break

  ordered = heapq.nsmallest(
    retained_candidates,
    candidates,
    key=lambda novel_key: _rank(
      BeamState(novel_key, ()), survivors, removed_columns, full,
      exponent, targets, lift_cache,
    ),
  )
  hit = None
  decoder_tests = 0
  for novel in ordered:
    decoder_tests += 1
    trial = [*survivors, *(
      Signal(f"symmetric_vector_{number}", column, 0,
             "symmetric_vector_output")
      for number, column in enumerate(novel)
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
    metadata = candidates[novel]
    hit = {
      "removed_indices": list(removed),
      "removed_names": [source[index].name for index in removed],
      "survivor_source_indices": survivor_source_indices,
      "cell": metadata["record"],
      "input_indices": list(metadata["selected"]),
      "input_names": [survivors[index].name for index in metadata["selected"]],
      "input_phases": [
        (metadata["phase_mask"] >> bit) & 1 for bit in range(input_count)
      ],
      "output_columns": list(metadata["outputs"]),
      "novel_columns": list(novel),
      "novel_state_count": len(novel),
      "offset": offset,
      "signals": [asdict(signal) for signal in updated],
      "radix_variables": 2 * (exponent - 1) + sum(
        signal.kind != "input" for signal in updated
      ),
    }
    break
  elapsed = time.monotonic() - started
  best_lift = max((value[0] for value in lift_cache.values()), default=0)
  best_candidate = None
  if ordered:
    novel = ordered[0]
    metadata = candidates[novel]
    best_candidate = {
      "novel_columns": list(novel),
      "lift_bits": lift_cache.get(novel, (0, 0))[0],
      "residual_weight": lift_cache.get(novel, (0, 0))[1],
      "cell": metadata["record"],
      "input_indices": list(metadata["selected"]),
      "input_names": [survivors[index].name for index in metadata["selected"]],
      "input_phases": [
        (metadata["phase_mask"] >> bit) & 1 for bit in range(input_count)
      ],
      "output_columns": list(metadata["outputs"]),
    }
  return {
    "format": "cryptoqubo.dyadic-symmetric-vector-window.v1",
    "status": "sat" if hit is not None else (
      "timeout" if timeout and elapsed >= timeout else "exhausted"
    ),
    "verified": hit is not None,
    "exponent": exponent,
    "removal_count": removal_count,
    "removal_index": removal_index,
    "closure_correct_removal_sets": len(removals),
    "input_count": input_count,
    "output_count": output_count,
    "feasible_cell_classes": len(records),
    "required_words": list(required_words),
    "generated_candidates": generated,
    "distinct_retained_candidates": len(candidates),
    "streaming_prunes": streaming_prunes,
    "decoder_tests": decoder_tests,
    "best_2adic_lift_bits": best_lift,
    "seconds": elapsed,
    "best_candidate": best_candidate,
    "result": hit,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--exponent", type=int, required=True)
  parser.add_argument("--removal-count", type=int, required=True)
  parser.add_argument("--removal-index", type=int, required=True)
  parser.add_argument("--input-count", type=int, required=True)
  parser.add_argument("--output-count", type=int, required=True)
  parser.add_argument("--retained-candidates", type=int, default=2048)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument(
    "--required-words", default="",
    help="optional comma-separated output words by Hamming weight",
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(
    args.exponent, args.removal_count, args.removal_index,
    args.input_count, args.output_count, args.retained_candidates,
    args.timeout,
    tuple(map(int, args.required_words.split(",")))
    if args.required_words else (),
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "exponent", "removal_index", "status", "verified",
    "best_2adic_lift_bits", "generated_candidates", "seconds",
  )}))


if __name__ == "__main__":
  main()
