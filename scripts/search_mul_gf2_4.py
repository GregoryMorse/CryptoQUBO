#!/usr/bin/env python3
"""Run bounded LP-free searches for direct ``GF(2^4)`` multiplication."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from time import monotonic

from compiler.gf2_multiplication_qubo import (
  make_mul_gf2_4_relation,
  mul_gf2_4_trade_clique_certificate,
)
from compiler.lazy_atom_qubo import synthesize_lazy_atom_qubo
from compiler.trade_qubo import find_trade_syndrome_coloring


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--auxiliaries", type=int, default=3)
  parser.add_argument(
    "--method",
    choices=("trade", "atom"),
    default="atom",
  )
  parser.add_argument("--time-limit", type=float, default=240.0)
  parser.add_argument("--conflict-budget", type=int, default=10_000_000)
  parser.add_argument("--maximum-iterations", type=int, default=100_000)
  parser.add_argument(
    "--k8-rref",
    action="store_true",
    help="canonicalize the eight forced K8 pair syndromes",
  )
  parser.add_argument(
    "--output",
    type=Path,
    default=Path("research_results/atom_qubo/mul-gf2-4-search.json"),
  )
  args = parser.parse_args()
  if args.auxiliaries < 0:
    parser.error("--auxiliaries must be nonnegative")
  if args.time_limit <= 0:
    parser.error("--time-limit must be positive")
  if args.conflict_budget <= 0:
    parser.error("--conflict-budget must be positive")
  if args.k8_rref and (
      args.method != "trade" or args.auxiliaries != 3
  ):
    parser.error("--k8-rref is a width-three trade-search option")

  relation = make_mul_gf2_4_relation()
  started = monotonic()
  if args.method == "trade":
    pairs = (
      mul_gf2_4_trade_clique_certificate().vertices
      if args.k8_rref else None
    )
    result = find_trade_syndrome_coloring(
      relation,
      12,
      args.auxiliaries,
      rref_syndrome_pairs=pairs,
      conflict_budget=args.conflict_budget,
    )
    payload = {
      "relation": "mul_gf2_4",
      "method": "octahedral-trade-syndrome",
      "semantic_variables": 12,
      "auxiliaries": args.auxiliaries,
      "status": result.status,
      "message": result.message,
      "elapsed_seconds": monotonic() - started,
      "hyperedges": len(result.hyperedges),
      "sat_variables": result.sat_variables,
      "sat_clauses": result.sat_clauses,
      "k8_rref": args.k8_rref,
      "colors": list(result.colors),
    }
  else:
    last_report = -1

    def progress(
        stage: str,
        statistics: dict[str, int | float | str],
    ) -> None:
      nonlocal last_report
      elapsed = int(float(statistics.get("elapsed", 0.0)))
      if (
          stage not in {
            "compact-hypermetric-cap",
            "compact-catalog",
            "compact-cnf",
          }
          and elapsed // 30 <= last_report
      ):
        return
      last_report = elapsed // 30
      print(stage, json.dumps(statistics, sort_keys=True), flush=True)

    result = synthesize_lazy_atom_qubo(
      relation,
      12,
      args.auxiliaries,
      time_limit=args.time_limit,
      maximum_iterations=args.maximum_iterations,
      coverage_batch_size=256,
      eager_compatibility_limit=20_000_000,
      max_eager_hypermetric_checks=5_000_000,
      progress=progress,
    )
    payload = {
      "relation": "mul_gf2_4",
      "method": "certified-local-atom-SAT",
      "semantic_variables": 12,
      "auxiliaries": args.auxiliaries,
      "status": result.status,
      "message": result.message,
      "elapsed_seconds": monotonic() - started,
      "atom_count": result.atom_count,
      "catalog_complete": result.catalog_complete,
      "sat_iterations": result.sat_iterations,
      "coverage_clauses": result.coverage_clauses,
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
      "method", "status", "elapsed_seconds", "auxiliaries",
    )
  }, sort_keys=True))


if __name__ == "__main__":
  main()
