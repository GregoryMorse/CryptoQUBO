#!/usr/bin/env python3
"""Extract and locally synthesize the final dyadic lift obstruction.

For a decoder that is feasible modulo 2**b but not 2**(b+1), an exact
particular solution modulo 2**b determines a Boolean correction column e:

    target = A*w + 2**b * e  (mod 2**(b+1)).

Exposing e therefore closes the next lift exactly.  This tool finds minimal
supports for e among the existing DAG signals, then tests both its scalar
graph and joint multi-output graphs with existing companion signals for an
exact zero-hidden-auxiliary quadratic separator.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system  # noqa: E402
from scripts.search_dyadic_quotient_module_cells import (  # noqa: E402
  _compile_case, _extension_solution,
)
from scripts.search_joint_dyadic_vector_cell import exact_cell_separator  # noqa: E402


def _truth_words(
    inputs: tuple[int, ...], outputs: tuple[int, ...], rows: int,
) -> tuple[int, ...] | None:
  values: dict[int, int] = {}
  for row in range(rows):
    pattern = sum(((column >> row) & 1) << bit
                  for bit, column in enumerate(inputs))
    word = sum(((column >> row) & 1) << bit
               for bit, column in enumerate(outputs))
    incumbent = values.get(pattern)
    if incumbent is not None and incumbent != word:
      return None
    values[pattern] = word
  if len(values) != 1 << len(inputs):
    return None
  return tuple(values[pattern] for pattern in range(1 << len(inputs)))


def _gf2_particular(equations: list[int], variable_count: int) -> int | None:
  """Solve packed GF(2) equations; return one solution with free bits zero."""
  pivots: dict[int, int] = {}
  coefficient_mask = (1 << variable_count) - 1
  for equation in equations:
    value = equation
    while value & coefficient_mask:
      pivot = (value & coefficient_mask).bit_length() - 1
      incumbent = pivots.get(pivot)
      if incumbent is None:
        pivots[pivot] = value
        break
      value ^= incumbent
    else:
      if (value >> variable_count) & 1:
        return None
  solution = 0
  for pivot in sorted(pivots):
    equation = pivots[pivot]
    rhs = (equation >> variable_count) & 1
    known = (equation & coefficient_mask & ~(1 << pivot) & solution).bit_count() & 1
    if rhs ^ known:
      solution |= 1 << pivot
  return solution


def _gauged_function(
    residual: int,
    support: tuple[int, ...],
    columns: tuple[int, ...],
    rows: int,
) -> tuple[int, int, tuple[int, ...]] | None:
  """Find residual XOR an affine decoder column that depends on support."""
  full = (1 << rows) - 1
  gauge = (full, *columns)
  first_by_pattern: dict[int, int] = {}
  equations = []
  for row in range(rows):
    pattern = sum(((columns[index] >> row) & 1) << bit
                  for bit, index in enumerate(support))
    first = first_by_pattern.setdefault(pattern, row)
    if first == row:
      continue
    coefficients = sum(
      ((((column >> row) ^ (column >> first)) & 1) << index)
      for index, column in enumerate(gauge)
    )
    rhs = ((residual >> row) ^ (residual >> first)) & 1
    equations.append(coefficients | (rhs << len(gauge)))
  solution = _gf2_particular(equations, len(gauge))
  if solution is None:
    return None
  transformed = residual
  for index, column in enumerate(gauge):
    if (solution >> index) & 1:
      transformed ^= column
  words = _truth_words(
    tuple(columns[index] for index in support), (transformed,), rows,
  )
  if words is None:
    # The equations prove consistency on reachable local patterns, but a
    # support made of dependent DAG signals need not realize the full Boolean
    # input cube.  Defer such don't-care cells to the joint completion lane;
    # this first exact pass requests a reusable total relation cell.
    return None
  return transformed, solution, words


def _enumerate_gauged_truths(
    residual: int,
    support: tuple[int, ...],
    columns: tuple[int, ...],
    rows: int,
) -> list[dict]:
  """Enumerate every distinct total truth function in one affine gauge class."""
  full = (1 << rows) - 1
  gauge = (full, *columns)
  first_by_pattern: dict[int, int] = {}
  equations: list[tuple[int, int]] = []
  for row in range(rows):
    pattern = sum(((columns[index] >> row) & 1) << bit
                  for bit, index in enumerate(support))
    first = first_by_pattern.setdefault(pattern, row)
    if first == row:
      continue
    coefficient = sum(
      ((((column >> row) ^ (column >> first)) & 1) << index)
      for index, column in enumerate(gauge)
    )
    rhs = ((residual >> row) ^ (residual >> first)) & 1
    equations.append((coefficient, rhs))
  distinct: dict[int, int] = {}
  for mask in range(1 << len(gauge)):
    if any(((coefficient & mask).bit_count() & 1) != rhs
           for coefficient, rhs in equations):
      continue
    transformed = residual
    for index, column in enumerate(gauge):
      if (mask >> index) & 1:
        transformed ^= column
    words = _truth_words(
      tuple(columns[index] for index in support), (transformed,), rows,
    )
    if words is None:
      continue
    code = sum(word << pattern for pattern, word in enumerate(words))
    distinct.setdefault(code, mask)
  result = []
  for code, mask in distinct.items():
    anf = [(code >> pattern) & 1 for pattern in range(1 << len(support))]
    for bit in range(len(support)):
      for pattern in range(1 << len(support)):
        if (pattern >> bit) & 1:
          anf[pattern] ^= anf[pattern ^ (1 << bit)]
    terms = [pattern for pattern, value in enumerate(anf) if value]
    result.append({
      "truth_code": code,
      "gauge_solution_bits": mask,
      "weight": code.bit_count(),
      "anf_degree": max((term.bit_count() for term in terms), default=0),
      "anf_terms": len(terms),
    })
  result.sort(key=lambda item: (
    item["anf_degree"], item["anf_terms"], item["weight"],
    item["truth_code"],
  ))
  return result


def extract(seed_path: Path, maximum_support: int, maximum_companions: int) -> dict:
  seed = json.loads(seed_path.read_text(encoding="utf-8"))
  best = seed.get("best_candidate")
  if not best or int(best.get("represented_bits", 0)) >= int(seed["exponent"]):
    raise ValueError("seed does not contain an incomplete best candidate")
  exponent = int(seed["exponent"])
  lift = int(best["represented_bits"])
  _source, survivors, removed, base, target_syndrome, _full = _compile_case(
    exponent, int(seed["removal_count"]), int(seed["removal_index"]),
  )
  novel = tuple(map(int, best["novel_columns"]))
  matrix = tuple(
    (*row, *((column >> row_index) & 1 for column in novel))
    for row_index, row in enumerate(base.matrix)
  )
  modulus = 1 << exponent
  low_modulus = 1 << lift
  target = tuple(pow(1 + 2 * row, -1, modulus)
                 for row in range(len(matrix)))
  solved = solve_power_of_two_modular_linear_system(
    matrix, target, low_modulus,
  )
  if solved is None:
    raise AssertionError("recorded lift is not feasible at its claimed width")
  weights = solved.particular
  residual_bits = []
  for row, expected in zip(matrix, target):
    delta = (expected - sum(value * weight
                            for value, weight in zip(row, weights))) % modulus
    if delta not in (0, low_modulus):
      raise AssertionError("particular lift did not leave a Boolean obstruction")
    residual_bits.append(delta // low_modulus)
  residual = sum(bit << row for row, bit in enumerate(residual_bits))
  closed_lift, closed_weights = _extension_solution(
    base, target_syndrome, (*novel, residual),
  )
  if closed_lift != exponent or closed_weights is None:
    raise AssertionError("extracted correction column did not close the decoder")

  columns = tuple(signal.column for signal in survivors) + novel
  names = tuple(signal.name for signal in survivors) + tuple(
    f"nested_state_{index}" for index in range(len(novel))
  )
  rows = len(matrix)
  supports = []
  for size in range(1, min(maximum_support, len(columns)) + 1):
    for indices in itertools.combinations(range(len(columns)), size):
      gauged = _gauged_function(residual, indices, columns, rows)
      if gauged is None:
        continue
      supports.append((indices, *gauged))
    if supports:
      break

  results = []
  support_records = []
  for indices, gauged_residual, gauge_solution, scalar_words in supports:
    inputs = tuple(columns[index] for index in indices)
    gauged_lift, gauged_weights = _extension_solution(
      base, target_syndrome, (*novel, gauged_residual),
    )
    if gauged_lift != exponent or gauged_weights is None:
      raise AssertionError("affine-gauged residual did not preserve closure")
    support_records.append({
      "input_indices": list(indices),
      "input_names": [names[index] for index in indices],
      "gauge_solution_bits": gauge_solution,
      "gauged_residual_column": gauged_residual,
      "truth_words": list(scalar_words),
    })
    deterministic_companions = []
    for index, column in enumerate(columns):
      if index in indices or column == residual:
        continue
      words = _truth_words(inputs, (column,), rows)
      if words is not None:
        deterministic_companions.append((index, column))
    found = False
    for companion_count in range(maximum_companions + 1):
      for companions in itertools.combinations(
          deterministic_companions, companion_count,
      ):
        output_columns = (gauged_residual, *(item[1] for item in companions))
        truth = _truth_words(inputs, output_columns, rows)
        if truth is None:
          raise AssertionError("deterministic companion disappeared")
        coefficients = exact_cell_separator(
          truth, len(inputs), len(output_columns),
        )
        if coefficients is None:
          continue
        results.append({
          "input_indices": list(indices),
          "input_names": [names[index] for index in indices],
          "gauge_solution_bits": gauge_solution,
          "gauged_residual_column": gauged_residual,
          "companion_indices": [item[0] for item in companions],
          "companion_names": [names[item[0]] for item in companions],
          "truth_words": list(truth),
          "coefficient_vector": list(coefficients),
          "maximum_absolute_coefficient": max(map(abs, coefficients)),
          "nnz": sum(value != 0 for value in coefficients),
          "l1_norm": sum(map(abs, coefficients)),
        })
        found = True
      if found:
        break

  return {
    "format": "cryptoqubo.dyadic-residual-cell-target.v1",
    "seed": str(seed_path),
    "exponent": exponent,
    "represented_bits_before": lift,
    "represented_bits_after_exposing_residual": closed_lift,
    "removed_indices": list(removed),
    "novel_columns": list(novel),
    "particular_weights_mod_low": list(weights),
    "residual_column": residual,
    "residual_weight": sum(residual_bits),
    "minimum_support": len(supports[0][0]) if supports else None,
    "support_count": len(supports),
    "supports": support_records,
    "first_support_gauge_truth_candidates": (
      _enumerate_gauged_truths(
        residual, supports[0][0], columns, rows,
      ) if supports else []
    ),
    "quadratic_cells": results,
    "verified_decoder_closure": True,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--seed", type=Path, required=True)
  parser.add_argument("--maximum-support", type=int, default=6)
  parser.add_argument("--maximum-companions", type=int, default=2)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = extract(args.seed, args.maximum_support, args.maximum_companions)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "minimum_support": payload["minimum_support"],
    "support_count": payload["support_count"],
    "quadratic_cells": len(payload["quadratic_cells"]),
    "residual_weight": payload["residual_weight"],
  }))


if __name__ == "__main__":
  main()
