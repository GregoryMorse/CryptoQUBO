#!/usr/bin/env python3
"""Recover the lost six-auxiliary 3-by-3 sparse-patch certificate."""

from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from itertools import combinations
from pathlib import Path

from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo
from compiler.potential_qubo import _row_from_index

from discover_multiplication_potential import multiplication_relation


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--start", type=int, default=0)
  parser.add_argument("--stop", type=int)
  parser.add_argument("--candidate-time-limit", type=float, default=30)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  relation = multiplication_relation(3, 3)
  rows = tuple(_row_from_index(index, 12) for index in range(1 << 12))
  products = tuple((first, second) for first in range(3) for second in range(3))
  columns = tuple(
    tuple(
      (row[first] & row[3 + second]) if relation(*row) else 0
      for row in rows
    )
    for first, second in products
  )
  # Recovered from the exact July 16 certificate: p12 is complemented on
  # exactly the symmetric 3*6 and 6*3 multiplication rows.
  patched = tuple(
    (
      (row[1] & row[5]) ^ int((
        4 * row[0] + 2 * row[1] + row[2],
        4 * row[3] + 2 * row[4] + row[5],
      ) in ((3, 6), (6, 3)))
    ) if relation(*row) else 0
    for row in rows
  )
  candidates = tuple(combinations(
    tuple(index for index, product in enumerate(products) if product != (1, 2)),
    5,
  ))
  stop = len(candidates) if args.stop is None else min(args.stop, len(candidates))
  records = []
  for candidate_index in range(args.start, stop):
    candidate = candidates[candidate_index]
    result = synthesize_fixed_witness_qubo(
      relation,
      12,
      tuple(columns[index] for index in candidate) + (patched,),
      time_limit=args.candidate_time_limit,
      cut_batch_size=4096,
    )
    record = {
      "candidate_index": candidate_index,
      "products": [products[index] for index in candidate],
      "status": result.status,
      "iterations": result.iterations,
      "cuts": result.cuts,
      "elapsed": result.elapsed,
      "message": result.message,
    }
    records.append(record)
    print(json.dumps(record), flush=True)
    if result.status == "sat":
      output = {
        "status": "sat",
        "products": [products[index] for index in candidate],
        "patched_product": [1, 2],
        "patched_operand_pairs": [[3, 6], [6, 3]],
        "encoding": asdict(result),
        "attempts": records,
      }
      rendered = json.dumps(output, indent=2) + "\n"
      if args.output is None:
        print(rendered, end="")
      else:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered)
        print(args.output)
      return
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({
      "status": "not-found",
      "attempts": records,
    }, indent=2) + "\n")


if __name__ == "__main__":
  main()
