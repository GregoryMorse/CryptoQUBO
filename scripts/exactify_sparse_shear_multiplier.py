#!/usr/bin/env python3
"""Exactify a learned multiplier codebook after a sparse truth-table shear."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo
from compiler.multiplication_qubo import (
  make_rectangular_multiplication_relation,
  three_by_four_seven_aux_masks,
  three_by_three_four_aux_masks,
)


def sheared_columns(
    second_width: int,
    event_first: int,
    event_second: int,
    coordinates: tuple[int, ...],
    *,
    source_columns: tuple[tuple[int, ...], ...] | None = None,
) -> tuple[tuple[int, ...], ...]:
  if second_width not in (3, 4):
    raise ValueError("only checked-in widths 3 and 4 are supported")
  masks = None if source_columns is not None else (
    three_by_three_four_aux_masks()
    if second_width == 3 else three_by_four_seven_aux_masks()
  )
  auxiliary_count = len(source_columns) if source_columns is not None else len(masks)
  if any(not 0 <= coordinate < auxiliary_count for coordinate in coordinates):
    raise ValueError("a shear coordinate is outside the auxiliary codebook")
  semantic_count = 2 * (3 + second_width)
  columns = (
    [list(column) for column in source_columns]
    if source_columns is not None else
    [
      [(mask >> row) & 1 for row in range(1 << semantic_count)]
      for mask in masks
    ]
  )
  if not 0 <= event_first < 8 or not 0 <= event_second < (1 << second_width):
    raise ValueError("event operands are outside the multiplier domain")
  row = int(
    f"{event_first:03b}{event_second:0{second_width}b}"
    f"{event_first * event_second:0{3 + second_width}b}",
    2,
  )
  for coordinate in coordinates:
    columns[coordinate][row] ^= 1
  return tuple(tuple(column) for column in columns)


def parse_coordinates(text: str) -> tuple[int, ...]:
  try:
    result = tuple(int(value) for value in text.split(",") if value)
  except ValueError as error:
    raise argparse.ArgumentTypeError(str(error)) from error
  if not result:
    raise argparse.ArgumentTypeError("at least one coordinate is required")
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--second-width", type=int, choices=(3, 4), required=True)
  parser.add_argument("--event-first", type=int, required=True)
  parser.add_argument("--event-second", type=int, required=True)
  parser.add_argument("--coordinates", type=parse_coordinates, required=True)
  parser.add_argument("--source-json", type=Path)
  parser.add_argument("--time-limit", type=float, default=600)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  semantic_count = 2 * (3 + args.second_width)
  source_columns = None
  if args.source_json is not None:
    source_payload = json.loads(args.source_json.read_text(encoding="utf-8"))
    if source_payload.get("status") != "sat":
      raise ValueError("the source JSON is not an exact certificate")
    source_columns = tuple(
      tuple(map(int, column))
      for column in source_payload["auxiliary_truth_columns"]
    )
  result = synthesize_fixed_witness_qubo(
    make_rectangular_multiplication_relation(3, args.second_width),
    semantic_count,
    sheared_columns(
      args.second_width,
      args.event_first,
      args.event_second,
      args.coordinates,
      source_columns=source_columns,
    ),
    time_limit=args.time_limit,
    maximum_iterations=3000,
    cut_batch_size=8192,
  )
  payload = {
    "format": "cryptoqubo.sparse-shear-multiplier-exactification.v1",
    "second_width": args.second_width,
    "event": [args.event_first, args.event_second],
    "coordinates": list(args.coordinates),
    "source_json": None if args.source_json is None else str(args.source_json),
    **asdict(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(args.output)


if __name__ == "__main__":
  main()
