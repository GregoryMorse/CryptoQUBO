#!/usr/bin/env python3
"""Run a resumable scalable exposure for one sparse 4-by-4 patch."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path

from compiler.scalable_exposure_qubo import (
  synthesize_fixed_multiplication_witness_qubo,
)


def _parse_flips(value: str) -> tuple[tuple[int, int], ...]:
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
  parser.add_argument("source_checkpoint", type=Path)
  parser.add_argument("--flips", type=_parse_flips, required=True)
  parser.add_argument("--time-limit", type=float, default=300)
  parser.add_argument("--separator-time", type=float, default=30)
  parser.add_argument("--resume", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  source = json.loads(args.source_checkpoint.read_text())
  source_attempt = source["attempts"][-1]
  products = tuple(tuple(pair) for pair in source_attempt["products"])
  source_rows = tuple(source_attempt["result"]["cut_row_indices"])
  scaffold = tuple(_partial_product(*pair) for pair in products[:-1])
  seed = _partial_product(*products[-1])
  flip_set = set(args.flips)

  def patched(left, right):
    return seed(left, right) ^ int((left, right) in flip_set)

  inherited = source_rows
  if args.resume is not None:
    saved = json.loads(args.resume.read_text())
    if tuple(tuple(pair) for pair in saved["flips"]) != args.flips:
      raise ValueError("resume patch does not match --flips")
    inherited = tuple(saved["result"]["cut_row_indices"])

  result = synthesize_fixed_multiplication_witness_qubo(
    4,
    4,
    scaffold + (patched,),
    time_limit=args.time_limit,
    separator_time_limit=args.separator_time,
    initial_cut_rows=inherited,
    progress=lambda event: print(json.dumps(event), flush=True),
  )
  payload = {
    "source_checkpoint": str(args.source_checkpoint),
    "products": products,
    "seed_product": products[-1],
    "flips": args.flips,
    "result": asdict(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n")
  print(args.output)


if __name__ == "__main__":
  main()
