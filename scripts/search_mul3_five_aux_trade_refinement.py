#!/usr/bin/env python3
"""Search 3x3 five-auxiliary QUBOs from four-signal trade covers.

Each cheap circuit cover supplies four fixed auxiliary truth columns.  The
fifth column is unrestricted on the 64 satisfying multiplication rows and is
learned by the exact SAT/Farkas refinement loop.  Results, including exact
conflicts, are written after every cover so completed work survives an
interrupted campaign.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.multiplication_qubo import (
  make_rectangular_multiplication_relation,
  three_by_three_sparse_patch_masks,
)
from compiler.refinement_cegar_qubo import (
  OneBitRefinementConflict,
  synthesize_one_bit_refinement_qubo,
)


def _operand_row(semantic_row: int) -> int:
  first = (semantic_row >> 9) & 0b111
  second = (semantic_row >> 6) & 0b111
  return first | (second << 3)


def _semantic_column(column: int) -> tuple[int, ...]:
  return tuple(
    (column >> _operand_row(row)) & 1 for row in range(1 << 12)
  )


def _write(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("cover_catalog", type=Path)
  parser.add_argument("--start", type=int, default=0)
  parser.add_argument("--stop", type=int)
  parser.add_argument("--time-limit", type=float, default=600)
  parser.add_argument("--maximum-iterations", type=int, default=100_000)
  parser.add_argument("--output", type=Path, required=True)
  parser.add_argument(
    "--resume",
    action="store_true",
    help="retain completed attempts already present in the output file",
  )
  args = parser.parse_args()

  catalog = json.loads(args.cover_catalog.read_text(encoding="utf-8"))
  covers = catalog.get("covers") or [catalog["selected"]]
  stop = len(covers) if args.stop is None else min(args.stop, len(covers))
  if not 0 <= args.start <= stop:
    raise ValueError("invalid cover slice")

  attempts = []
  if args.resume and args.output.exists():
    previous = json.loads(args.output.read_text(encoding="utf-8"))
    attempts = list(previous.get("attempts", ()))
  completed = {int(attempt["cover_index"]) for attempt in attempts}
  winner = next(
    (attempt for attempt in attempts if attempt.get("status") == "sat"),
    None,
  )
  seed = tuple(
    (three_by_three_sparse_patch_masks()[-1] >> row) & 1
    for row in range(1 << 12)
  )

  for cover_index in range(args.start, stop):
    if winner is not None or cover_index in completed:
      continue
    cover = covers[cover_index]
    scaffold = tuple(
      _semantic_column(int(candidate["column"], 16)) for candidate in cover
    )

    def progress(_event, data):
      conflicts = int(data["conflicts"])
      if conflicts <= 10 or conflicts % 100 == 0:
        print(json.dumps({"cover_index": cover_index, **data}), flush=True)

    result = synthesize_one_bit_refinement_qubo(
      make_rectangular_multiplication_relation(3, 3),
      12,
      scaffold,
      seed_column=seed,
      time_limit=args.time_limit,
      maximum_iterations=args.maximum_iterations,
      cut_batch_size=4096,
      progress=progress,
    )
    record = {
      "cover_index": cover_index,
      "selected_expressions": [
        candidate["expression"] for candidate in cover
      ],
      **asdict(result),
    }
    attempts.append(record)
    if result.status == "sat":
      winner = record
    payload = {
      "format": "cryptoqubo.mul3-five-aux-trade-refinement.v1",
      "relation": "unsigned-3-by-3-multiplication",
      "auxiliaries": 5,
      "cover_catalog": str(args.cover_catalog),
      "candidate_range": [args.start, stop],
      "status": "sat" if winner is not None else "in-progress",
      "winner": winner,
      "attempts": attempts,
    }
    _write(args.output, payload)
    print(json.dumps({
      "cover_index": cover_index,
      "status": result.status,
      "sat_iterations": result.sat_iterations,
      "conflicts": len(result.conflicts),
      "elapsed": result.elapsed,
      "message": result.message,
    }), flush=True)

  payload = {
    "format": "cryptoqubo.mul3-five-aux-trade-refinement.v1",
    "relation": "unsigned-3-by-3-multiplication",
    "auxiliaries": 5,
    "cover_catalog": str(args.cover_catalog),
    "candidate_range": [args.start, stop],
    "status": "sat" if winner is not None else "not-found",
    "winner": winner,
    "attempts": attempts,
    "scope_note": (
      "not-found excludes one unrestricted refinement of only the tested "
      "four-signal circuit covers; it is not a global five-auxiliary lower bound"
    ),
  }
  _write(args.output, payload)
  print(args.output)


if __name__ == "__main__":
  main()
