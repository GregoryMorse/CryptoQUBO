#!/usr/bin/env python3
"""Search 14-witness 4-by-4 QUBOs by omitting one partial product."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path

from compiler.scalable_exposure_qubo import (
  synthesize_fixed_multiplication_witness_qubo,
)


def _parse_pairs(value: str) -> tuple[tuple[int, int], ...]:
  return tuple(
    tuple(int(coordinate) for coordinate in item.split(":"))
    for item in value.split(",")
  )


def _partial_product(first: int, second: int):
  return lambda left, right: (
    ((left >> (3 - first)) & 1) & ((right >> (3 - second)) & 1)
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument(
    "--omit-pairs",
    type=_parse_pairs,
    default=((2, 2), (1, 1), (2, 1), (1, 2), (0, 0)),
  )
  parser.add_argument("--time-limit", type=float, default=300)
  parser.add_argument("--separator-time", type=float, default=60)
  parser.add_argument("--resume", type=Path)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  low = (3, 3)
  attempts = []
  inherited_rows = ()
  if args.resume is not None:
    saved = json.loads(args.resume.read_text())
    prior_attempts = saved.get("attempts", ())
    if len(args.omit_pairs) != 1 or not prior_attempts:
      raise ValueError("resume requires one omission matching a prior attempt")
    prior = prior_attempts[-1]
    if tuple(prior["omitted"]) != args.omit_pairs[0]:
      raise ValueError("resume omission does not match the prior checkpoint")
    inherited_rows = tuple(prior["result"].get("cut_row_indices", ()))
  for omitted in args.omit_pairs:
    if len(omitted) != 2 or any(not 0 <= value < 4 for value in omitted):
      raise ValueError("omitted partial products must be 4-by-4 coordinates")
    if omitted == low:
      raise ValueError("the low partial product is already shared with y0")
    products = tuple(
      (first, second)
      for first in range(4)
      for second in range(4)
      if (first, second) not in (low, omitted)
    )
    result = synthesize_fixed_multiplication_witness_qubo(
      4,
      4,
      tuple(_partial_product(*product) for product in products),
      time_limit=args.time_limit,
      separator_time_limit=args.separator_time,
      initial_cut_rows=inherited_rows,
      progress=lambda event: print(json.dumps(event), flush=True),
    )
    record = {
      "omitted": omitted,
      "products": products,
      "result": asdict(result),
    }
    attempts.append(record)
    print(json.dumps({
      "omitted": omitted,
      "status": result.status,
      "iterations": result.iterations,
      "cuts": result.cuts,
      "separator_calls": result.separator_calls,
      "seconds": result.elapsed,
      "message": result.message,
    }), flush=True)
    if result.status == "sat":
      break

  payload = {
    "status": next(("sat" for attempt in attempts
                    if attempt["result"]["status"] == "sat"), "not-found"),
    "attempts": attempts,
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered)
    print(args.output)


if __name__ == "__main__":
  main()
