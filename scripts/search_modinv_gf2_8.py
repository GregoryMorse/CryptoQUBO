#!/usr/bin/env python3
"""Run a bounded LP-free direct-QUBO search for ``modinv_gf2_8``."""

from __future__ import annotations

import argparse
import json
from itertools import product
from pathlib import Path
from time import monotonic

from compiler.gf2_inversion_qubo import (
  make_gf2_inversion_relation,
  modinv_gf2_8_quadratic_trade_auxiliary,
)
from compiler.lazy_atom_qubo import synthesize_lazy_atom_qubo
from compiler.trade_qubo import find_trade_syndrome_coloring


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--auxiliaries", type=int, default=1)
  parser.add_argument("--time-limit", type=float, default=180.0)
  parser.add_argument("--maximum-iterations", type=int, default=100_000)
  parser.add_argument("--coverage-batch-size", type=int, default=256)
  parser.add_argument("--eager-compatibility-limit", type=int, default=20_000_000)
  parser.add_argument(
    "--max-eager-hypermetric-checks",
    type=int,
    default=5_000_000,
  )
  parser.add_argument(
    "--seed-trade-coloring",
    action="store_true",
    help="fix auxiliary labels to the first exact trade-coloring solution",
  )
  parser.add_argument(
    "--seed-quadratic-trade-anf",
    action="store_true",
    help="fix the one auxiliary to the degree-two ANF trade solution",
  )
  parser.add_argument(
    "--output",
    type=Path,
    default=Path(
      "research_results/atom_qubo/modinv-gf2-8-lazy-atom.json"
    ),
  )
  args = parser.parse_args()
  if (
      args.seed_trade_coloring and args.auxiliaries < 1
  ):
    parser.error("--seed-trade-coloring requires at least one auxiliary")
  if args.seed_quadratic_trade_anf and args.auxiliaries != 1:
    parser.error("--seed-quadratic-trade-anf requires --auxiliaries 1")
  if args.seed_trade_coloring and args.seed_quadratic_trade_anf:
    parser.error("choose only one trade seed")

  relation = make_gf2_inversion_relation(8)
  known_columns = None
  if args.seed_trade_coloring:
    trade = find_trade_syndrome_coloring(
      relation, 16, args.auxiliaries
    )
    if trade.status != "sat":
      raise AssertionError("the one-bit trade coloring unexpectedly failed")
    known_columns = tuple(
      tuple(
        0 if color < 0 else (
          color >> (args.auxiliaries - 1 - coordinate)
        ) & 1
        for color in trade.colors
      )
      for coordinate in range(args.auxiliaries)
    )
  elif args.seed_quadratic_trade_anf:
    known_columns = (
      tuple(
        modinv_gf2_8_quadratic_trade_auxiliary(bits)
        for bits in product((0, 1), repeat=16)
      ),
    )

  last_report = 0.0

  def progress(stage: str, statistics: dict[str, int | float | str]) -> None:
    nonlocal last_report
    elapsed = float(statistics.get("elapsed", 0.0))
    if stage.startswith("compact-compatibility") and elapsed-last_report < 10:
      return
    last_report = elapsed
    print(stage, json.dumps(statistics, sort_keys=True), flush=True)

  started = monotonic()
  result = synthesize_lazy_atom_qubo(
    relation,
    16,
    args.auxiliaries,
    time_limit=args.time_limit,
    maximum_iterations=args.maximum_iterations,
    coverage_batch_size=args.coverage_batch_size,
    eager_compatibility_limit=args.eager_compatibility_limit,
    max_eager_hypermetric_checks=args.max_eager_hypermetric_checks,
    known_auxiliary_truth_columns=known_columns,
    progress=progress,
  )
  payload = {
    "relation": "modinv_gf2_8",
    "semantic_variables": 16,
    "auxiliaries": args.auxiliaries,
    "status": result.status,
    "message": result.message,
    "elapsed_seconds": monotonic() - started,
    "atom_count": result.atom_count,
    "catalog_complete": result.catalog_complete,
    "sat_iterations": result.sat_iterations,
    "coverage_clauses": result.coverage_clauses,
    "seed_trade_coloring": args.seed_trade_coloring,
    "seed_quadratic_trade_anf": args.seed_quadratic_trade_anf,
    "selected_atom_indices": list(result.selected_atom_indices),
    "selected_atom_sources": list(result.selected_atom_sources),
    "coefficients": (
      list(result.coefficients) if result.coefficients is not None else None
    ),
    "auxiliary_truth_columns": [
      list(column) for column in result.auxiliary_truth_columns
    ],
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n")
  print(json.dumps({
    key: payload[key] for key in (
      "status", "elapsed_seconds", "atom_count",
      "sat_iterations", "coverage_clauses",
    )
  }, sort_keys=True))


if __name__ == "__main__":
  main()
