#!/usr/bin/env python3
"""Enumerate all max-Q2 companion pairs for exposed 3-input parity.

For each unordered pair of Boolean functions f,g on three inputs, and for
both parity phases, solve the exact six-variable relation

    (y0,y1,y2) = (parity_phase(x), f(x), g(x)).

The three outputs are exposed reusable coordinates; there are no hidden
auxiliaries.  Input permutations and swapping f/g preserve the max-Q2 box and
are used as an exact quotient.  Input/output complementation is not used as a
quotient because it need not preserve entrywise coefficient bounds.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import time


def scalar_value(code: int, word: int) -> int:
  return (code >> word) & 1


def transform_scalar(code: int, permutation: tuple[int, ...]) -> int:
  transformed = 0
  for target in range(8):
    source = sum(((target >> permutation[index]) & 1) << index for index in range(3))
    transformed |= scalar_value(code, source) << target
  return transformed


def pair_orbit(first: int, second: int) -> frozenset[tuple[int, int]]:
  return frozenset(
    tuple(sorted((transform_scalar(first, permutation), transform_scalar(second, permutation))))
    for permutation in itertools.permutations(range(3))
  )


def canonical_pairs() -> tuple[tuple[tuple[int, int], tuple[tuple[int, int], ...]], ...]:
  seen: set[tuple[int, int]] = set()
  result = []
  for first in range(256):
    for second in range(first, 256):
      pair = (first, second)
      if pair in seen:
        continue
      members = pair_orbit(first, second)
      canonical = min(members)
      seen.update(members)
      result.append((canonical, tuple(sorted(members))))
  if len(seen) != 256 * 257 // 2:
    raise AssertionError("parity-companion pair quotient is incomplete")
  return tuple(result)


def feature_row(bits: tuple[int, ...]) -> tuple[int, ...]:
  return (
    1,
    *bits,
    *(bits[first] * bits[second]
      for first in range(len(bits))
      for second in range(first + 1, len(bits))),
  )


def solve_pair(
    first: int, second: int, parity_complement: bool,
    bound: int, timeout: float,
) -> dict:
  import gurobipy as gp

  rows = tuple(itertools.product((0, 1), repeat=6))
  features = tuple(feature_row(row) for row in rows)
  valid = []
  for row in rows:
    word = sum(row[bit] << bit for bit in range(3))
    expected = (
      ((word.bit_count() & 1) ^ parity_complement),
      scalar_value(first, word),
      scalar_value(second, word),
    )
    valid.append(tuple(row[3:]) == expected)
  model = gp.Model(f"parity_companion_{first}_{second}_{int(parity_complement)}")
  model.Params.OutputFlag = 0
  model.Params.Threads = 1
  model.Params.TimeLimit = timeout
  coefficient = model.addVars(
    len(features[0]), lb=-bound, ub=bound, vtype=gp.GRB.INTEGER, name="q"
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
    raise AssertionError("parity-companion certificate failed exhaustive verification")
  result = {
    "companion_codes": [first, second],
    "parity_complement": parity_complement,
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
  pairs = canonical_pairs()
  jobs = tuple(
    (pair, members, parity_complement)
    for pair, members in pairs
    for parity_complement in (False, True)
  )
  selected = jobs[args.shard_index::args.shard_count]
  records = []
  for position, (pair, members, parity_complement) in enumerate(selected, 1):
    record = solve_pair(*pair, parity_complement, args.bound, args.timeout)
    record["safe_orbit_members"] = [list(member) for member in members]
    record["safe_orbit_size"] = len(members)
    records.append(record)
    if position % 128 == 0 or record["status"] == "unknown":
      print(json.dumps({
        "processed": position,
        "jobs_in_shard": len(selected),
        "sat": sum(item["status"] == "sat" for item in records),
        "unsat": sum(item["status"] == "unsat" for item in records),
        "unknown": sum(item["status"] == "unknown" for item in records),
      }), flush=True)
  payload = {
    "format": "cryptoqubo.parity-companion-q2-cell-census.v1",
    "physical_variables": 6,
    "coefficient_bound": args.bound,
    "unordered_companion_pairs": 256 * 257 // 2,
    "safe_pair_classes": len(pairs),
    "total_jobs_with_parity_phase": len(jobs),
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
