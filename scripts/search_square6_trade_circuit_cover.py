#!/usr/bin/env python3
"""Find a cheap circuit-column codebook candidate for six-bit squaring."""

from __future__ import annotations

from dataclasses import asdict
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.trade_circuit_cover import enumerate_trade_circuit_covers
from sat_qubo.binary_square import binary_square_relation_table


def _input_row(semantic_row: int) -> int:
  return (semantic_row >> 12) & 0b111111


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "--output",
    type=Path,
    default=Path(
      "research_results/binary_square/width6-trade-circuit-cover.json"
    ),
  )
  parser.add_argument("--covers", type=int, default=8)
  args = parser.parse_args()
  results = enumerate_trade_circuit_covers(
    binary_square_relation_table(6),
    18,
    6,
    _input_row,
    limit=args.covers,
  )
  if not results:
    raise RuntimeError("the circuit library has no trade cover")
  result = results[0]
  rendered_covers = [
    [
      {
        **asdict(candidate),
        "column": hex(candidate.column),
        "trade_hits": hit_count,
      }
      for candidate, hit_count in zip(
        cover.selected, cover.selected_hit_counts
      )
    ]
    for cover in results
  ]
  payload = {
    "format": "cryptoqubo.trade-circuit-cover.v1",
    "relation": "unsigned-6-bit-square",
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
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )
  print(json.dumps({
    "status": result.status,
    "hyperedges": len(result.hyperedges),
    "candidate_count": len(result.candidates),
    "selected_count": len(result.selected),
  }, indent=2))
  print(args.output)


if __name__ == "__main__":
  main()
