#!/usr/bin/env python3
"""Search a four-auxiliary 3x3 multiplier from learned five-bit seeds."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.alternating_relation_exposure_qubo import (
  search_alternating_relation_qubo,
)
from compiler.multiplication_qubo import make_rectangular_multiplication_relation


def four_column_seed(
  certificate: Path,
  omitted_coordinate: int,
) -> tuple[tuple[int, ...], ...]:
  if not 0 <= omitted_coordinate < 5:
    raise ValueError("omitted coordinate must be in 0..4")
  payload = json.loads(certificate.read_text(encoding="utf-8"))
  columns = payload["encoding"]["auxiliary_truth_columns"]
  if len(columns) != 5 or any(len(column) != 1 << 12 for column in columns):
    raise ValueError("certificate does not contain a five-bit 3x3 codebook")
  return tuple(
    tuple(map(int, column))
    for index, column in enumerate(columns)
    if index != omitted_coordinate
  )


def trade_cover_seed(
  catalog: Path,
  cover_index: int,
) -> tuple[tuple[int, ...], ...]:
  payload = json.loads(catalog.read_text(encoding="utf-8"))
  covers = payload.get("covers") or [payload["selected"]]
  if not 0 <= cover_index < len(covers):
    raise ValueError("trade-cover index is outside the catalog")
  columns = tuple(int(candidate["column"], 16) for candidate in covers[cover_index])
  if len(columns) != 4:
    raise ValueError("trade cover does not contain four coordinates")

  def operand_row(semantic_row: int) -> int:
    first = (semantic_row >> 9) & 0b111
    second = (semantic_row >> 6) & 0b111
    return first | (second << 3)

  return tuple(
    tuple((column >> operand_row(row)) & 1 for row in range(1 << 12))
    for column in columns
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--certificate", type=Path)
  parser.add_argument("--trade-cover", type=Path)
  parser.add_argument("--cover-index", type=int, default=0)
  parser.add_argument("--omit", type=int, default=0)
  parser.add_argument("--random-codebook", action="store_true")
  parser.add_argument("--time-limit", type=float, default=900)
  parser.add_argument("--iterations", type=int, default=200)
  parser.add_argument("--initial-rows", type=int, default=4096)
  parser.add_argument("--separation-batch-size", type=int, default=4096)
  parser.add_argument("--separation-rounds", type=int, default=2)
  parser.add_argument("--perturb-groups", type=int, default=8)
  parser.add_argument("--top-k", type=int, default=8)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  if args.random_codebook:
    initial = None
  elif args.trade_cover is not None:
    initial = trade_cover_seed(args.trade_cover, args.cover_index)
  else:
    if args.certificate is None:
      parser.error("--certificate is required unless --random-codebook is used")
    initial = four_column_seed(args.certificate, args.omit)

  def report(event) -> None:
    print(json.dumps(event), flush=True)

  result = search_alternating_relation_qubo(
    make_rectangular_multiplication_relation(3, 3),
    12,
    4,
    initial_auxiliary_truth_columns=initial,
    time_limit=args.time_limit,
    maximum_iterations=args.iterations,
    initial_rows=args.initial_rows,
    separation_batch_size=args.separation_batch_size,
    separation_rounds_per_iteration=args.separation_rounds,
    perturb_groups=args.perturb_groups,
    top_k=args.top_k,
    seed=args.seed,
    threads=args.threads,
    progress=report,
  )
  payload = {
    "format": "cryptoqubo.mul3-four-aux-alternating.v1",
    "relation": "unsigned-3-by-3-multiplication",
    "auxiliaries": 4,
    "certificate": None if args.random_codebook else str(args.certificate),
    "trade_cover": (
      str(args.trade_cover) if args.trade_cover is not None else None
    ),
    "cover_index": args.cover_index if args.trade_cover is not None else None,
    "omitted_coordinate": None if args.random_codebook else args.omit,
    "random_codebook": args.random_codebook,
    "seed": args.seed,
    **asdict(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(args.output)


if __name__ == "__main__":
  main()
