#!/usr/bin/env python3
"""Complete max-Q2 census of deterministic 3-input/2-output relation cells.

There are 4^8 = 65,536 maps F:{0,1}^3 -> {0,1}^2.  Input-coordinate and
output-coordinate permutations preserve the entrywise QUBO coefficient box,
so this program solves one exact ILP per orbit under S3 x S2.  It deliberately
does not quotient input or output complementation, which can increase bounded
QUBO coefficients.

Each SAT certificate describes a zero-hidden-auxiliary five-variable cell:
the two outputs are exposed circuit coordinates and can be reused downstream.
Every certificate is exhaustively checked over all 32 physical assignments.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import time


INPUTS = 3
OUTPUTS = 2
INPUT_WORDS = 1 << INPUTS
TOTAL_FUNCTIONS = 1 << (OUTPUTS * INPUT_WORDS)


def output_word(code: int, input_word: int) -> int:
  return (code >> (OUTPUTS * input_word)) & ((1 << OUTPUTS) - 1)


def transform_code(
    code: int, permutation: tuple[int, ...], swap_outputs: bool,
) -> int:
  transformed = 0
  for target_word in range(INPUT_WORDS):
    source_word = sum(
      ((target_word >> permutation[index]) & 1) << index
      for index in range(INPUTS)
    )
    word = output_word(code, source_word)
    if swap_outputs:
      word = ((word & 1) << 1) | ((word >> 1) & 1)
    transformed |= word << (OUTPUTS * target_word)
  return transformed


def orbit(code: int) -> frozenset[int]:
  return frozenset(
    transform_code(code, permutation, swap)
    for permutation in itertools.permutations(range(INPUTS))
    for swap in (False, True)
  )


def canonical_codes() -> tuple[tuple[int, tuple[int, ...]], ...]:
  seen: set[int] = set()
  result = []
  for code in range(TOTAL_FUNCTIONS):
    if code in seen:
      continue
    members = orbit(code)
    canonical = min(members)
    seen.update(members)
    result.append((canonical, tuple(sorted(members))))
  if len(seen) != TOTAL_FUNCTIONS:
    raise AssertionError("relation-cell orbit enumeration is incomplete")
  return tuple(result)


def feature_row(bits: tuple[int, ...]) -> tuple[int, ...]:
  return (
    1,
    *bits,
    *(bits[first] * bits[second]
      for first in range(len(bits))
      for second in range(first + 1, len(bits))),
  )


def solve_code(code: int, bound: int, timeout: float) -> dict:
  import gurobipy as gp

  rows = tuple(itertools.product((0, 1), repeat=INPUTS + OUTPUTS))
  features = tuple(feature_row(row) for row in rows)
  valid = tuple(
    sum(row[INPUTS + bit] << bit for bit in range(OUTPUTS))
    == output_word(code, sum(row[bit] << bit for bit in range(INPUTS)))
    for row in rows
  )
  model = gp.Model(f"vector_cell_{code}")
  model.Params.OutputFlag = 0
  model.Params.Threads = 1
  model.Params.TimeLimit = timeout
  coefficient = model.addVars(
    len(features[0]), lb=-bound, ub=bound,
    vtype=gp.GRB.INTEGER, name="q",
  )
  for feature, is_valid in zip(features, valid):
    energy = gp.quicksum(
      value * coefficient[index]
      for index, value in enumerate(feature) if value
    )
    model.addConstr(energy == 0 if is_valid else energy >= 1)
  model.setObjective(0.0)
  started = time.monotonic()
  model.optimize()
  elapsed = time.monotonic() - started
  status = (
    "unsat" if model.Status == gp.GRB.INFEASIBLE
    else "sat" if model.SolCount else "unknown"
  )
  vector = (
    tuple(int(round(coefficient[index].X)) for index in range(len(features[0])))
    if model.SolCount else ()
  )
  energies = tuple(
    sum(value * q for value, q in zip(feature, vector))
    for feature in features
  ) if vector else ()
  verified = bool(vector) and all(
    energy >= 0 and ((energy == 0) == is_valid)
    for energy, is_valid in zip(energies, valid)
  )
  if vector and not verified:
    raise AssertionError("relation-cell QUBO failed exhaustive verification")
  result = {
    "canonical_code": code,
    "output_words_lsb_first": [output_word(code, word) for word in range(INPUT_WORDS)],
    "status": status,
    "verified": verified,
    "seconds": elapsed,
    "nodes": float(model.NodeCount),
    "coefficient_vector": list(vector),
    "nnz": sum(value != 0 for value in vector) if vector else None,
    "L1": sum(abs(value) for value in vector) if vector else None,
  }
  model.dispose()
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--bound", type=int, default=2)
  parser.add_argument("--timeout", type=float, default=5.0)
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
    record = solve_code(code, args.bound, args.timeout)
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
    "format": (
      "cryptoqubo.vector-output-q2-cell-census.v1" if args.bound == 2
      else "cryptoqubo.vector-output-bounded-cell-census.v1"
    ),
    "input_count": INPUTS,
    "output_count": OUTPUTS,
    "physical_variables": INPUTS + OUTPUTS,
    "coefficient_bound": args.bound,
    "total_functions": TOTAL_FUNCTIONS,
    "total_permutation_classes": len(classes),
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
