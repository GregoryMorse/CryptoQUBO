#!/usr/bin/env python3
"""Enumerate coefficient-unbounded symmetric multi-output QUBO cells.

A cell is specified by one output word for every input Hamming weight.  Output
permutations and complementations preserve unbounded quadratic feasibility,
so only one canonical representative of that exact orbit is solved.  Every
positive LP solution is rationalized to integer coefficients and exhaustively
verified on the full Boolean cube.
"""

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

from scripts.enumerate_vector_output_q2_cells import feature_row


def output_word(code: int, weight: int, output_count: int) -> int:
  return (code >> (output_count * weight)) & ((1 << output_count) - 1)


def transform_code(
    code: int,
    input_count: int,
    output_count: int,
    permutation: tuple[int, ...],
    complement_mask: int,
) -> int:
  transformed = 0
  for weight in range(input_count + 1):
    source = output_word(code, weight, output_count)
    target = sum(((source >> permutation[index]) & 1) << index
                 for index in range(output_count))
    target ^= complement_mask
    transformed |= target << (output_count * weight)
  return transformed


def canonical_codes(
    input_count: int, output_count: int,
) -> tuple[tuple[int, tuple[int, ...]], ...]:
  total = 1 << (output_count * (input_count + 1))
  seen = set()
  result = []
  transforms = tuple(itertools.product(
    itertools.permutations(range(output_count)), range(1 << output_count),
  ))
  for code in range(total):
    if code in seen:
      continue
    members = frozenset(
      transform_code(code, input_count, output_count, permutation, mask)
      for permutation, mask in transforms
    )
    seen.update(members)
    result.append((min(members), tuple(sorted(members))))
  return tuple(result)


def solve_code(
    code: int,
    input_count: int,
    output_count: int,
    denominator_limit: int = 1_000_000,
) -> dict:
  rows = tuple(itertools.product((0, 1), repeat=input_count + output_count))
  features = np.asarray(tuple(feature_row(row) for row in rows), dtype=float)
  valid = tuple(
    sum(row[input_count + bit] << bit for bit in range(output_count))
    == output_word(code, sum(row[:input_count]), output_count)
    for row in rows
  )
  valid_rows = features[np.asarray(valid, dtype=bool)]
  invalid_rows = features[~np.asarray(valid, dtype=bool)]
  started = time.monotonic()
  result = linprog(
    np.zeros(features.shape[1]),
    A_ub=-invalid_rows, b_ub=-np.ones(len(invalid_rows)),
    A_eq=valid_rows, b_eq=np.zeros(len(valid_rows)),
    bounds=[(None, None)] * features.shape[1], method="highs",
  )
  vector = None
  if result.success:
    rationals = tuple(
      Fraction(float(value)).limit_denominator(denominator_limit)
      for value in result.x
    )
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
    if all(energy >= 0 and ((energy == 0) == is_valid)
           for energy, is_valid in zip(energies, valid)):
      vector = tuple(integers)
  status = "sat" if vector is not None else (
    "unsat" if result.status == 2 else "unknown"
  )
  return {
    "canonical_code": code,
    "output_words_by_weight": [
      output_word(code, weight, output_count)
      for weight in range(input_count + 1)
    ],
    "status": status,
    "verified": vector is not None,
    "seconds": time.monotonic() - started,
    "coefficient_vector": list(vector or ()),
    "maximum_absolute_coefficient": (
      max(map(abs, vector), default=0) if vector is not None else None
    ),
    "nnz": sum(value != 0 for value in vector) if vector is not None else None,
    "L1": sum(abs(value) for value in vector) if vector is not None else None,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--input-count", type=int, required=True)
  parser.add_argument("--output-count", type=int, required=True)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shard_count:
    raise ValueError("invalid shard index/count")
  classes = canonical_codes(args.input_count, args.output_count)
  records = []
  for position, (code, members) in enumerate(
      classes[args.shard_index::args.shard_count], 1,
  ):
    record = solve_code(code, args.input_count, args.output_count)
    record["orbit_members"] = list(members)
    record["orbit_size"] = len(members)
    records.append(record)
    if position % 128 == 0:
      print(json.dumps({
        "processed": position,
        "sat": sum(item["status"] == "sat" for item in records),
        "unknown": sum(item["status"] == "unknown" for item in records),
      }), flush=True)
  payload = {
    "format": "cryptoqubo.symmetric-vector-cell-census.v1",
    "input_count": args.input_count,
    "output_count": args.output_count,
    "coefficient_bound": None,
    "total_functions": 1 << (
      args.output_count * (args.input_count + 1)
    ),
    "total_output_alias_classes": len(classes),
    "shard_index": args.shard_index,
    "shard_count": args.shard_count,
    "records": records,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)


if __name__ == "__main__":
  main()
