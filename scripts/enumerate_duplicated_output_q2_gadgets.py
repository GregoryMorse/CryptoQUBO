#!/usr/bin/env python3
"""Enumerate the complete duplicated-output max-Q2 gate alphabet.

For every Boolean function on two or three inputs, solve the exact fixed-zero
relation ``z=w=f(inputs)`` over all integer quadratic functions with
coefficients in [-2,2].  Every SAT certificate is exhaustively rechecked.

NPN classes (input permutation/negation and output negation) are reported for
structural interpretation only.  They are never used to skip a solve because
Boolean complementation need not preserve an entrywise QUBO coefficient box.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import time


def function_value(code: int, inputs: tuple[int, ...]) -> int:
  index = sum(bit << position for position, bit in enumerate(inputs))
  return (code >> index) & 1


def essential_input_indices(code: int, input_count: int) -> tuple[int, ...]:
  return tuple(
    bit
    for bit in range(input_count)
    if any(
      ((code >> word) & 1) != ((code >> (word | (1 << bit))) & 1)
      for word in range(1 << input_count)
      if not ((word >> bit) & 1)
    )
  )


def feature_row(bits: tuple[int, ...]) -> tuple[int, ...]:
  return (
    1,
    *bits,
    *(bits[first] * bits[second]
      for first in range(len(bits))
      for second in range(first + 1, len(bits))),
  )


def transform_code(
    code: int,
    input_count: int,
    permutation: tuple[int, ...],
    complement_mask: int,
    output_complement: int,
) -> int:
  transformed = 0
  for target in itertools.product((0, 1), repeat=input_count):
    source = tuple(
      target[permutation[index]] ^ ((complement_mask >> index) & 1)
      for index in range(input_count)
    )
    value = function_value(code, source) ^ output_complement
    target_index = sum(bit << position for position, bit in enumerate(target))
    transformed |= value << target_index
  return transformed


def npn_canonical(code: int, input_count: int) -> int:
  return min(
    transform_code(code, input_count, permutation, complement_mask, output)
    for permutation in itertools.permutations(range(input_count))
    for complement_mask in range(1 << input_count)
    for output in (0, 1)
  )


def npn_canonical_map(input_count: int) -> dict[int, int]:
  """Return all NPN canonical labels, constructing each orbit once."""
  total = 1 << (1 << input_count)
  result: dict[int, int] = {}
  for code in range(total):
    if code in result:
      continue
    orbit = {
      transform_code(code, input_count, permutation, complement_mask, output)
      for permutation in itertools.permutations(range(input_count))
      for complement_mask in range(1 << input_count)
      for output in (0, 1)
    }
    canonical = min(orbit)
    for member in orbit:
      result[member] = canonical
  if len(result) != total:
    raise AssertionError("NPN orbit census is incomplete")
  return result


def solve_function(
    code: int,
    input_count: int,
    bound: int,
    timeout: float,
    threads: int,
    canonical_code: int | None = None,
    output_copies: int = 2,
) -> dict:
  import gurobipy as gp

  physical_count = input_count + output_copies
  rows = tuple(itertools.product((0, 1), repeat=physical_count))
  features = tuple(feature_row(row) for row in rows)
  valid = tuple(
    all(output == function_value(code, row[:input_count])
        for output in row[input_count:])
    for row in rows
  )
  dimension = len(features[0])
  model = gp.Model(f"duplicated_gate_{input_count}_{code}")
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.TimeLimit = timeout
  coefficient = model.addVars(
    dimension, lb=-bound, ub=bound, vtype=gp.GRB.INTEGER, name="q",
  )
  used = model.addVars(dimension, vtype=gp.GRB.BINARY, name="used")
  for index in range(dimension):
    model.addConstr(coefficient[index] <= bound * used[index])
    model.addConstr(coefficient[index] >= -bound * used[index])
  for row, is_valid in zip(features, valid):
    energy = gp.quicksum(
      value * coefficient[index]
      for index, value in enumerate(row) if value
    )
    model.addConstr(energy == 0 if is_valid else energy >= 1)
  model.setObjective(used.sum(), gp.GRB.MINIMIZE)
  started = time.monotonic()
  model.optimize()
  elapsed = time.monotonic() - started
  status = (
    "unsat" if model.Status == gp.GRB.INFEASIBLE
    else "sat" if model.SolCount
    else "unknown"
  )
  vector = (
    tuple(int(round(coefficient[index].X)) for index in range(dimension))
    if model.SolCount else ()
  )
  energies = tuple(
    sum(value * q for value, q in zip(row, vector))
    for row in features
  ) if vector else ()
  verified = bool(vector) and all(
    energy >= 0 and ((energy == 0) == is_valid)
    for energy, is_valid in zip(energies, valid)
  )
  result = {
    "function_code": code,
    "truth_table_lsb_first": [
      (code >> index) & 1 for index in range(1 << input_count)
    ],
    "essential_inputs": list(essential_input_indices(code, input_count)),
    "essential_arity": len(essential_input_indices(code, input_count)),
    "npn_canonical_code": (
      npn_canonical(code, input_count)
      if canonical_code is None else canonical_code
    ),
    "status": status,
    "verified": verified,
    "seconds": elapsed,
    "nodes": float(model.NodeCount),
    "nnz": sum(value != 0 for value in vector) if vector else None,
    "positive_gap": min(
      (energy for energy in energies if energy > 0), default=None,
    ),
    "coefficient_vector": list(vector),
  }
  model.dispose()
  return result


def summarize(
    records: list[dict], input_count: int, bound: int,
    output_copies: int = 2,
) -> str:
  sat = [record for record in records if record["status"] == "sat"]
  by_class = {}
  for record in sat:
    by_class.setdefault(record["npn_canonical_code"], []).append(record)
  lines = [
    "# Complete duplicated-output Boolean gadget census",
    f"# inputs={input_count} output_copies={output_copies} "
    f"physical_vars={input_count + output_copies} max|Q|={bound}",
    f"# functions={len(records)} sat={len(sat)} "
    f"unsat={sum(r['status'] == 'unsat' for r in records)} "
    f"unknown={sum(r['status'] == 'unknown' for r in records)} "
    f"sat_npn_classes={len(by_class)}",
    "# canonical-code sat-functions best-nnz example-code truth-table",
  ]
  for canonical, members in sorted(by_class.items()):
    best = min(members, key=lambda record: (record["nnz"], record["function_code"]))
    lines.append(
      f"npn={canonical} count={len(members)} best-nnz={best['nnz']} "
      f"example={best['function_code']} "
      f"table={''.join(map(str, best['truth_table_lsb_first']))}"
    )
  return "\n".join(lines) + "\n"


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--inputs", type=int, choices=(2, 3, 4), default=3)
  parser.add_argument("--output-copies", type=int, choices=(1, 2, 3, 4), default=2)
  parser.add_argument("--bound", type=int, default=2)
  parser.add_argument("--timeout", type=float, default=10.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--start-code", type=int, default=0)
  parser.add_argument("--stop-code", type=int)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  total = 1 << (1 << args.inputs)
  stop = total if args.stop_code is None else min(total, args.stop_code)
  if not 0 <= args.start_code <= stop:
    raise ValueError("invalid function-code shard")
  canonical = npn_canonical_map(args.inputs)
  records = []
  for code in range(args.start_code, stop):
    record = solve_function(
      code, args.inputs, args.bound, args.timeout, args.threads,
      canonical[code], args.output_copies,
    )
    records.append(record)
    if (code - args.start_code) % 256 == 255 or record["status"] == "unknown":
      print(json.dumps({
        "processed": code - args.start_code + 1,
        "sat": sum(item["status"] == "sat" for item in records),
        "unsat": sum(item["status"] == "unsat" for item in records),
        "unknown": sum(item["status"] == "unknown" for item in records),
      }), flush=True)
  payload = {
    "format": "cryptoqubo.duplicated-output-gadget-census.v1",
    "input_count": args.inputs,
    "physical_variables": args.inputs + args.output_copies,
    "output_copies": args.output_copies,
    "coefficient_bound": args.bound,
    "start_code": args.start_code,
    "stop_code": stop,
    "total_functions": total,
    "records": records,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  text_path = args.output.with_suffix(".txt")
  temporary = text_path.with_suffix(text_path.suffix + ".tmp")
  temporary.write_text(
    summarize(records, args.inputs, args.bound, args.output_copies),
    encoding="utf-8",
  )
  temporary.replace(text_path)


if __name__ == "__main__":
  main()
