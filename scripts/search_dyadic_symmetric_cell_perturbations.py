#!/usr/bin/env python3
"""Exact local resynthesis around a dyadic symmetric-vector near miss."""

from __future__ import annotations

import argparse
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.derive_dyadic_compact_state_lift import solve_modular_affine_weights
from scripts.derive_dyadic_quadratic_gate_lift import Signal, verify
from scripts.enumerate_vector_output_q2_cells import feature_row
from scripts.search_dyadic_majority_cut_rewrites import (
  _build_verified_source, _closure_correct_removals,
)
from scripts.search_dyadic_vector_cell_windows import _remap_survivors


def _solve_map(words: tuple[int, ...]) -> tuple[int, ...] | None:
  input_count, output_count = 5, 2
  rows = tuple(itertools.product((0, 1), repeat=input_count + output_count))
  features = np.asarray(tuple(feature_row(row) for row in rows), dtype=float)
  valid = np.asarray([
    sum(row[input_count + bit] << bit for bit in range(output_count))
    == words[sum(row[bit] << bit for bit in range(input_count))]
    for row in rows
  ], dtype=bool)
  result = linprog(
    np.zeros(features.shape[1]),
    A_ub=-features[~valid], b_ub=-np.ones((~valid).sum()),
    A_eq=features[valid], b_eq=np.zeros(valid.sum()),
    bounds=[(None, None)] * features.shape[1], method="highs",
  )
  if not result.success:
    return None
  rationals = tuple(Fraction(float(value)).limit_denominator(1_000_000)
                    for value in result.x)
  denominator = math.lcm(*(value.denominator for value in rationals))
  integers = [value.numerator * (denominator // value.denominator)
              for value in rationals]
  divisor = math.gcd(*integers)
  if divisor:
    integers = [value // divisor for value in integers]
  energies = tuple(
    sum(int(feature) * coefficient
        for feature, coefficient in zip(row, integers))
    for row in features
  )
  if not all(energy >= 0 and ((energy == 0) == is_valid)
             for energy, is_valid in zip(energies, valid)):
    return None
  return tuple(integers)


def _truth_columns(
    inputs: tuple[int, ...], words: tuple[int, ...], rows: int,
) -> tuple[int, int]:
  outputs = [0, 0]
  for row in range(rows):
    pattern = sum(((column >> row) & 1) << bit
                  for bit, column in enumerate(inputs))
    word = words[pattern]
    outputs[0] |= (word & 1) << row
    outputs[1] |= ((word >> 1) & 1) << row
  return tuple(outputs)


def search(seed_path: Path, maximum_radius: int, timeout: float) -> dict:
  seed = json.loads(seed_path.read_text(encoding="utf-8"))
  best = seed["best_candidate"]
  exponent = int(seed["exponent"])
  removal_count = int(seed["removal_count"])
  removal_index = int(seed["removal_index"])
  _e, _offset, source = _build_verified_source(exponent)
  removed = _closure_correct_removals(source, removal_count)[removal_index]
  survivors, survivor_source_indices = _remap_survivors(source, removed)
  selected = tuple(best["input_indices"])
  phases = tuple(best["input_phases"])
  rows = 1 << (exponent - 1)
  full = (1 << rows) - 1
  inputs = tuple(
    survivors[index].column ^ (full if phase else 0)
    for index, phase in zip(selected, phases)
  )
  by_weight = tuple(best["cell"]["output_words_by_weight"])
  base = tuple(by_weight[word.bit_count()] for word in range(32))
  existing = {}
  for index, signal in enumerate(survivors):
    existing.setdefault(signal.column, (index, 0))
    existing.setdefault(full ^ signal.column, (index, 1))
  started = time.monotonic()
  tested = 0
  feasible_maps = 0
  decoder_tests = 0
  result = None
  completed_radius = 0

  for radius in range(1, maximum_radius + 1):
    completed = True
    for positions in itertools.combinations(range(32), radius):
      choices = tuple(
        tuple(word for word in range(4) if word != base[position])
        for position in positions
      )
      for replacements in itertools.product(*choices):
        if timeout and time.monotonic() - started >= timeout:
          completed = False
          break
        words = list(base)
        for position, replacement in zip(positions, replacements):
          words[position] = replacement
        words_tuple = tuple(words)
        tested += 1
        coefficients = _solve_map(words_tuple)
        if coefficients is None:
          continue
        feasible_maps += 1
        outputs = _truth_columns(inputs, words_tuple, rows)
        novel = []
        for column in outputs:
          if column in existing or column in (0, full):
            continue
          representative = min(column, full ^ column)
          if representative not in novel:
            novel.append(representative)
        novel = tuple(sorted(novel))
        if not novel or len(novel) >= removal_count:
          continue
        decoder_tests += 1
        trial = [*survivors, *(
          Signal(f"perturbed_relation_{number}", column, 0,
                 "perturbed_relation_output")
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
        result = {
          "radius": radius,
          "changed_patterns": list(positions),
          "replacements": list(replacements),
          "truth_words": list(words_tuple),
          "coefficient_vector": list(coefficients),
          "maximum_absolute_coefficient": max(map(abs, coefficients)),
          "nnz": sum(value != 0 for value in coefficients),
          "input_indices": list(selected),
          "input_names": [survivors[index].name for index in selected],
          "input_phases": list(phases),
          "output_columns": list(outputs),
          "novel_columns": list(novel),
          "offset": offset,
          "signals": [signal.__dict__ for signal in updated],
          "radix_variables": 2 * (exponent - 1) + sum(
            signal.kind != "input" for signal in updated
          ),
        }
        break
      if result is not None or not completed:
        break
    if result is not None or not completed:
      break
    completed_radius = radius

  elapsed = time.monotonic() - started
  return {
    "format": "cryptoqubo.dyadic-symmetric-cell-perturbation.v1",
    "status": "sat" if result is not None else (
      "exhausted" if completed_radius == maximum_radius else "timeout"
    ),
    "verified": result is not None,
    "seed": str(seed_path),
    "exponent": exponent,
    "removal_count": removal_count,
    "removal_index": removal_index,
    "maximum_radius": maximum_radius,
    "completed_radius": completed_radius,
    "maps_tested": tested,
    "quadratically_feasible_maps": feasible_maps,
    "decoder_tests": decoder_tests,
    "seconds": elapsed,
    "result": result,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--seed", type=Path, required=True)
  parser.add_argument("--maximum-radius", type=int, default=2)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(args.seed, args.maximum_radius, args.timeout)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "removal_index", "status", "verified", "completed_radius",
    "maps_tested", "quadratically_feasible_maps", "seconds",
  )}))


if __name__ == "__main__":
  main()
