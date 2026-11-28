#!/usr/bin/env python3
"""Find a cheap circuit-column auxiliary codebook for 3-by-3 multiplication."""

from __future__ import annotations

from dataclasses import asdict
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.multiplication_qubo import make_rectangular_multiplication_relation
from compiler.trade_circuit_cover import (
  enumerate_trade_circuit_covers,
  generate_small_circuit_columns,
)


def _operand_row(semantic_row: int) -> int:
  first = (semantic_row >> 9) & 0b111
  second = (semantic_row >> 6) & 0b111
  return first | (second << 3)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--output", type=Path)
  parser.add_argument(
    "--covers", type=int, default=1,
    help="enumerate this many distinct minimum/near-minimum covers",
  )
  args = parser.parse_args()
  results = enumerate_trade_circuit_covers(
    make_rectangular_multiplication_relation(3, 3),
    12,
    6,
    _operand_row,
    limit=args.covers,
    candidates=generate_small_circuit_columns(
      6,
      symmetric_scopes=((0, 1, 2), (3, 4, 5), tuple(range(6))),
    ),
  )
  if not results:
    raise RuntimeError("the circuit library has no trade cover")
  result = results[0]

  def render_cover(cover):
    return [
      {
        **asdict(candidate),
        "column": hex(candidate.column),
        "trade_hits": hit_count,
      }
      for candidate, hit_count in zip(
        cover.selected, cover.selected_hit_counts
      )
    ]

  rendered_covers = [render_cover(cover) for cover in results]
  payload = {
    "format": "cryptoqubo.trade-circuit-cover.v1",
    "relation": "unsigned-3-by-3-multiplication",
    "scope": (
      "Coefficient-free necessary-condition cover. This is a circuit "
      "codebook candidate, not yet an ideal-QUBO certificate."
    ),
    "status": result.status,
    "hyperedges": len(result.hyperedges),
    "candidate_count": len(result.candidates),
    "selected_count": len(result.selected),
    "selected": rendered_covers[0],
    "covers": rendered_covers,
    "cover_count": len(rendered_covers),
    "objective": result.objective,
    "message": result.message,
  }
  encoded = json.dumps(payload, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(encoded, encoding="utf-8")
    print(args.output)
  else:
    print(encoded, end="")


if __name__ == "__main__":
  main()
