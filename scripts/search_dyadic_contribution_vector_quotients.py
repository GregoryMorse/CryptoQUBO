#!/usr/bin/env python3
"""Scan exact 3-to-2 quotients of the six exposed r=10 state coordinates.

The verified 24-variable modulus-1024 leaf has six nonlinear state columns.
For every triple of columns and every zero-auxiliary 3-input/2-output relation
cell, this program replaces the triple by the cell outputs.  It first solves
the exact residual affine decoder over Z/16Z.  Decoder-feasible charts are then
tested directly for an ideal quadratic graph.  A reported SAT is rationally
reconstructed and exhaustively verified on the complete 11-variable cube.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import itertools
import json
from math import gcd, lcm
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import linprog


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import qubo_features  # noqa: E402
from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system  # noqa: E402
from sat_qubo.relation_cell_catalog import (  # noqa: E402
  bounded_vector_relation_cells, unbounded_vector_relation_cells,
)
from scripts.search_dyadic_contribution_codebook import _target  # noqa: E402


MASK64 = (1 << 64) - 1


def _truth_code(vector_code: int, output_bit: int) -> int:
  return sum(((vector_code >> (2 * word + output_bit)) & 1) << word
             for word in range(8))


def _apply_truth(code: int, input_columns: tuple[int, int, int]) -> int:
  result = 0
  for row in range(64):
    word = sum(((column >> row) & 1) << bit
               for bit, column in enumerate(input_columns))
    result |= ((code >> word) & 1) << row
  return result


def _span_contains(columns: tuple[int, ...], target: int) -> bool:
  basis: dict[int, int] = {}
  for value in columns:
    while value:
      pivot = value.bit_length() - 1
      if pivot in basis:
        value ^= basis[pivot]
      else:
        basis[pivot] = value
        break
  while target:
    pivot = target.bit_length() - 1
    if pivot not in basis:
      return False
    target ^= basis[pivot]
  return True


def _integerize(values, max_denominator: int = 1_000_000) -> tuple[int, ...]:
  rational = [Fraction(float(value)).limit_denominator(max_denominator)
              for value in values]
  denominator = 1
  for value in rational:
    denominator = lcm(denominator, value.denominator)
  integers = [value.numerator * (denominator // value.denominator)
              for value in rational]
  divisor = 0
  for value in integers:
    divisor = gcd(divisor, abs(value))
  if not divisor:
    raise ValueError("zero polynomial")
  return tuple(value // divisor for value in integers)


def _strict_graph_qubo(columns: tuple[int, ...]):
  """Continuous exact separator for one deterministic six-input/five-state graph."""
  valid_words = {
    (input_word << 5) | sum(((column >> input_word) & 1) << (4 - bit)
                            for bit, column in enumerate(columns))
    for input_word in range(64)
  }
  features = np.asarray([
    qubo_features(tuple((word >> (10 - bit)) & 1 for bit in range(11)))
    for word in range(1 << 11)
  ], dtype=float)
  valid = np.asarray([word in valid_words for word in range(1 << 11)])
  result = linprog(
    np.zeros(features.shape[1]),
    A_ub=-features[~valid], b_ub=-np.ones((~valid).sum()),
    A_eq=features[valid], b_eq=np.zeros(valid.sum()),
    bounds=[(None, None)] * features.shape[1], method="highs",
  )
  if not result.success:
    return None
  coefficients = _integerize(result.x)
  energies = features.astype(object) @ np.asarray(coefficients, dtype=object)
  if any((energy == 0) != bool(is_valid)
         for energy, is_valid in zip(energies, valid)):
    raise AssertionError("rationalized graph QUBO failed exact verification")
  if min(energies) < 0:
    raise AssertionError("rationalized graph QUBO is negative")
  return coefficients


def scan(
    coefficient_bound: int | None, *, all_maps: bool = False,
    triple_index: int | None = None,
) -> dict:
  _table, codes, _seeds, _offset, _inputs, states = _target()
  targets = tuple(codes[:64])
  state_columns = tuple(signal.column & MASK64 for signal in states)
  cells = (() if all_maps else (
    unbounded_vector_relation_cells() if coefficient_bound is None
    else bounded_vector_relation_cells(coefficient_bound)
  ))
  map_codes = range(1 << 16) if all_maps else tuple(cell.code for cell in cells)
  cells_by_code = {cell.code: cell for cell in cells}
  scalar_codes = {_truth_code(code, output)
                  for code in map_codes for output in (0, 1)}
  input_columns = tuple(
    sum(((row >> bit) & 1) << row for row in range(64))
    for bit in range(6)
  )
  target_parity = sum((targets[row] & 1) << row for row in range(64))
  base_parity = (MASK64, *input_columns)
  started = time.monotonic()
  distinct = set()
  gf2_survivors = 0
  affine_survivors = []
  graph_tests = 0
  result = None
  triples = tuple(itertools.combinations(range(6), 3))
  if triple_index is not None:
    if not 0 <= triple_index < len(triples):
      raise ValueError(f"triple index must be in 0..{len(triples) - 1}")
    triples = (triples[triple_index],)
  for triple in triples:
    remaining = tuple(index for index in range(6) if index not in triple)
    selected_columns = tuple(state_columns[index] for index in triple)
    scalar_columns = {
      code: _apply_truth(code, selected_columns) for code in scalar_codes
    }
    for code in map_codes:
      columns = (
        *(state_columns[index] for index in remaining),
        scalar_columns[_truth_code(code, 0)],
        scalar_columns[_truth_code(code, 1)],
      )
      if columns in distinct:
        continue
      distinct.add(columns)
      if not _span_contains((*base_parity, *columns), target_parity):
        continue
      gf2_survivors += 1
      matrix = tuple(
        (1, *((row >> bit) & 1 for bit in range(6)),
         *((column >> row) & 1 for column in columns))
        for row in range(64)
      )
      solved = solve_power_of_two_modular_linear_system(matrix, targets, 16)
      if solved is None:
        continue
      affine_survivors.append({
        "removed_state_indices": list(triple),
        "cell_code": code,
        "cell_bound": (cells_by_code[code].coefficient_bound
                       if code in cells_by_code else None),
        "columns": list(columns),
        "decoder_mod16": list(solved.particular),
      })
      graph_tests += 1
      coefficients = _strict_graph_qubo(columns)
      if coefficients is not None:
        result = {
          **affine_survivors[-1],
          "cell": (cells_by_code[code].record()
                   if code in cells_by_code else None),
          "graph_coefficients": list(coefficients),
          "maximum_absolute_coefficient": max(map(abs, coefficients)),
          "nnz": sum(value != 0 for value in coefficients),
          "total_radix_variables": 23,
        }
        break
    if result is not None:
      break
  return {
    "format": "cryptoqubo.dyadic-contribution-vector-quotient.v1",
    "status": "sat" if result else "exhausted",
    "verified": result is not None,
    "all_boolean_maps": all_maps,
    "triple_index": triple_index,
    "coefficient_bound": coefficient_bound,
    "relation_cells": len(map_codes),
    "distinct_charts": len(distinct),
    "gf2_survivors": gf2_survivors,
    "affine_decoder_survivors": len(affine_survivors),
    "affine_survivor_records": affine_survivors,
    "strict_graph_tests": graph_tests,
    "seconds": time.monotonic() - started,
    "result": result,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--coefficient-bound", type=int,
                      choices=(2, 4, 8, 16))
  parser.add_argument("--all-maps", action="store_true")
  parser.add_argument("--triple-index", type=int)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = scan(
    args.coefficient_bound, all_maps=args.all_maps,
    triple_index=args.triple_index,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "coefficient_bound", "relation_cells",
    "distinct_charts", "gf2_survivors", "affine_decoder_survivors",
    "strict_graph_tests", "seconds",
  )}))


if __name__ == "__main__":
  main()
