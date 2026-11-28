#!/usr/bin/env python3
"""Complete coefficient-unbounded census of deterministic 3x2 QUBO cells.

For each safe S3 x S2 permutation class of maps
F:{0,1}^3 -> {0,1}^2, solve the rational feasibility problem

  E(x, F(x)) = 0,       E(x, y) >= 1 for y != F(x),

where E is an arbitrary quadratic polynomial on the five exposed ports.  No
coefficient box is imposed.  A floating LP result is never accepted directly:
it is rationalized, scaled to an integer vector, and exhaustively checked over
all 32 assignments.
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

from scripts.enumerate_vector_output_q2_cells import (
  INPUTS, OUTPUTS, canonical_codes, feature_row, output_word,
)


def _problem(code: int):
  rows = tuple(itertools.product((0, 1), repeat=INPUTS + OUTPUTS))
  features = np.asarray(tuple(feature_row(row) for row in rows), dtype=float)
  valid = tuple(
    sum(row[INPUTS + bit] << bit for bit in range(OUTPUTS))
    == output_word(code, sum(row[bit] << bit for bit in range(INPUTS)))
    for row in rows
  )
  valid_rows = np.asarray(
    [feature for feature, is_valid in zip(features, valid) if is_valid],
    dtype=float,
  )
  invalid_rows = np.asarray(
    [feature for feature, is_valid in zip(features, valid) if not is_valid],
    dtype=float,
  )
  return rows, features, valid, valid_rows, invalid_rows


def _integerize(
    solution: np.ndarray,
    features: np.ndarray,
    valid: tuple[bool, ...],
    denominator_limit: int,
) -> tuple[int, ...] | None:
  rationals = tuple(
    Fraction(float(value)).limit_denominator(denominator_limit)
    for value in solution
  )
  denominator = math.lcm(*(value.denominator for value in rationals))
  integers = [
    value.numerator * (denominator // value.denominator)
    for value in rationals
  ]
  divisor = math.gcd(*integers)
  if divisor:
    integers = [value // divisor for value in integers]
  energies = tuple(
    sum(int(feature) * coefficient
        for feature, coefficient in zip(row, integers))
    for row in features
  )
  if all(
      energy >= 0 and ((energy == 0) == is_valid)
      for energy, is_valid in zip(energies, valid)
  ):
    return tuple(integers)
  return None


def solve_code(
    code: int, timeout: float = 0.0, denominator_limit: int = 1_000_000,
) -> dict:
  _rows, features, valid, valid_rows, invalid_rows = _problem(code)
  started = time.monotonic()
  options = {"time_limit": timeout} if timeout else None
  result = linprog(
    np.zeros(features.shape[1]),
    A_ub=-invalid_rows,
    b_ub=-np.ones(len(invalid_rows)),
    A_eq=valid_rows,
    b_eq=np.zeros(len(valid_rows)),
    bounds=[(None, None)] * features.shape[1],
    method="highs",
    options=options,
  )
  elapsed = time.monotonic() - started
  vector = (
    _integerize(result.x, features, valid, denominator_limit)
    if result.success else None
  )
  # Rare numerical rationalization failures are unknown, never false UNSAT.
  status = "sat" if vector is not None else (
    "unsat" if result.status == 2 else "unknown"
  )
  return {
    "canonical_code": code,
    "output_words_lsb_first": [output_word(code, word) for word in range(8)],
    "status": status,
    "verified": vector is not None,
    "seconds": elapsed,
    "solver_status": int(result.status),
    "solver_message": str(result.message),
    "coefficient_vector": list(vector or ()),
    "maximum_absolute_coefficient": (
      max(map(abs, vector), default=0) if vector is not None else None
    ),
    "nnz": sum(value != 0 for value in vector) if vector is not None else None,
    "L1": sum(abs(value) for value in vector) if vector is not None else None,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--timeout", type=float, default=0.0)
  parser.add_argument("--denominator-limit", type=int, default=1_000_000)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shard_count:
    raise ValueError("invalid shard index/count")
  classes = canonical_codes()
  selected = classes[args.shard_index::args.shard_count]
  records = []
  for position, (code, members) in enumerate(selected, 1):
    record = solve_code(code, args.timeout, args.denominator_limit)
    record["orbit_members"] = list(members)
    record["orbit_size"] = len(members)
    records.append(record)
    if position % 128 == 0 or record["status"] == "unknown":
      print(json.dumps({
        "processed": position,
        "classes_in_shard": len(selected),
        "sat": sum(item["status"] == "sat" for item in records),
        "unsat": sum(item["status"] == "unsat" for item in records),
        "unknown": sum(item["status"] == "unknown" for item in records),
      }), flush=True)
  payload = {
    "format": "cryptoqubo.vector-output-unbounded-cell-census.v1",
    "input_count": INPUTS,
    "output_count": OUTPUTS,
    "physical_variables": INPUTS + OUTPUTS,
    "coefficient_bound": None,
    "total_functions": 1 << (OUTPUTS * (1 << INPUTS)),
    "total_permutation_classes": len(classes),
    "shard_index": args.shard_index,
    "shard_count": args.shard_count,
    "records": records,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  summary = [
    "# Coefficient-unbounded deterministic 3-input/2-output QUBO cells",
    "# code outputs orbit maxQ nnz L1",
  ]
  summary.extend(
    "code={canonical_code} outputs={outputs} orbit={orbit_size} "
    "maxQ={maximum_absolute_coefficient} nnz={nnz} L1={L1}".format(
      canonical_code=record["canonical_code"],
      outputs=tuple(record["output_words_lsb_first"]),
      orbit_size=record["orbit_size"],
      maximum_absolute_coefficient=record["maximum_absolute_coefficient"],
      nnz=record["nnz"], L1=record["L1"],
    )
    for record in records if record["status"] == "sat"
  )
  summary_path = args.output.with_suffix(".txt")
  summary_temporary = summary_path.with_suffix(summary_path.suffix + ".tmp")
  summary_temporary.write_text("\n".join(summary) + "\n", encoding="utf-8")
  summary_temporary.replace(summary_path)


if __name__ == "__main__":
  main()
