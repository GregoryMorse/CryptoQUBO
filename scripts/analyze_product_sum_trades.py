#!/usr/bin/env python3
"""Analyze coefficient-free auxiliary lower bounds for product sums."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from time import perf_counter

from compiler.product_sum_qubo import make_product_sum_relation
from compiler.trade_qubo import (
  find_trade_syndrome_coloring,
  octahedral_trade_hyperedges,
)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("term_count", type=int)
  parser.add_argument("--maximum-width", type=int, default=1)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.term_count <= 0:
    raise SystemExit("term_count must be positive")
  input_count = 2 * args.term_count + args.term_count.bit_length()
  relation = make_product_sum_relation(args.term_count)
  started = perf_counter()
  edges = octahedral_trade_hyperedges(relation, input_count)
  results = []
  for width in range(args.maximum_width + 1):
    result = find_trade_syndrome_coloring(relation, input_count, width)
    results.append({
      "width": width,
      "status": result.status,
      "sat_variables": result.sat_variables,
      "sat_clauses": result.sat_clauses,
      "message": result.message,
    })
    if result.status == "sat":
      break
  payload = {
    "term_count": args.term_count,
    "input_count": input_count,
    "hyperedge_count": len(edges),
    "elapsed": perf_counter() - started,
    "results": results,
  }
  rendered = json.dumps(payload, indent=2, sort_keys=True)
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered + "\n")
  print(rendered)


if __name__ == "__main__":
  main()
