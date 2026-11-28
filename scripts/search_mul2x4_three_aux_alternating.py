#!/usr/bin/env python3
"""Search a three-auxiliary 2x4 multiplier from an exact four-state gauge."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.alternating_relation_exposure_qubo import search_alternating_relation_qubo
from compiler.multiplication_qubo import make_rectangular_multiplication_relation


def quotient_seed(certificate: Path, direction: int) -> tuple[tuple[int, ...], ...]:
  if not 1 <= direction < 16:
    raise ValueError("direction must be a nonzero four-bit value")
  payload = json.loads(certificate.read_text(encoding="utf-8"))
  source = payload.get("encoding") or payload
  columns = tuple(tuple(map(int, column)) for column in source["auxiliary_truth_columns"])
  if len(columns) != 4 or any(len(column) != 1 << 12 for column in columns):
    raise ValueError("certificate does not contain a four-state 2x4 codebook")
  bits = tuple((direction >> (3 - index)) & 1 for index in range(4))
  pivot = bits.index(1)
  return tuple(
    tuple(
      value ^ (bits[index] & pivot_value)
      for value, pivot_value in zip(column, columns[pivot])
    )
    for index, column in enumerate(columns)
    if index != pivot
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--certificate", type=Path, required=True)
  parser.add_argument("--direction", type=lambda value: int(value, 0), required=True)
  parser.add_argument("--time-limit", type=float, default=7200)
  parser.add_argument("--iterations", type=int, default=2000)
  parser.add_argument("--separation-rounds", type=int, default=4)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--stable-separation", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  result = search_alternating_relation_qubo(
    make_rectangular_multiplication_relation(2, 4),
    12,
    3,
    initial_auxiliary_truth_columns=quotient_seed(args.certificate, args.direction),
    time_limit=args.time_limit,
    maximum_iterations=args.iterations,
    initial_rows=4096,
    separation_batch_size=4096,
    separation_rounds_per_iteration=args.separation_rounds,
    perturb_groups=16,
    top_k=8,
    seed=args.seed,
    threads=args.threads,
    stable_separation=args.stable_separation,
    progress=lambda event: print(json.dumps(event), flush=True),
  )
  payload = {
    "format": "cryptoqubo.mul2x4-three-aux-alternating.v1",
    "relation": "unsigned-2-by-4-multiplication",
    "source_certificate": str(args.certificate),
    "target_auxiliaries": 3,
    "quotient_direction": args.direction,
    "stable_separation": args.stable_separation,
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
