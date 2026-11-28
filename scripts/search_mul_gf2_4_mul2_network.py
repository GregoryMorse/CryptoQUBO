#!/usr/bin/env python3
"""Search fused MUL_GF2_2 networks and rank their compiled QUBO widths."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from compiler.mul2_network_qubo import (
  compile_mul_gf2_4_mul2_network_qubo,
  score_mul_gf2_4_mul2_network,
  search_mul_gf2_4_mul2_networks,
  verify_mul_gf2_4_mul2_network_qubo,
)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--atoms", type=int, default=3)
  parser.add_argument("--models", type=int, default=20)
  parser.add_argument("--input-quotient-cap", type=int, default=None)
  parser.add_argument("--compile-top", type=int, default=10)
  parser.add_argument(
    "--output",
    type=Path,
    default=Path(
      "research_results/atom_qubo/mul-gf2-4-mul2-network.json"
    ),
  )
  args = parser.parse_args()
  if args.compile_top < 0:
    parser.error("--compile-top must be nonnegative")

  result = search_mul_gf2_4_mul2_networks(
    atom_count=args.atoms,
    maximum_models=args.models,
    maximum_input_quotients=args.input_quotient_cap,
  )
  ranked = sorted(
    [
      (score_mul_gf2_4_mul2_network(network), index, network)
      for index, network in enumerate(result.networks)
    ],
    key=lambda item: (
      item[0].auxiliary_count,
      item[0].input_quotient_columns,
      item[0].output_quotient_columns,
      item[1],
    ),
  )
  compiled = []
  for fast, source, network in ranked[:args.compile_top]:
    encoding = compile_mul_gf2_4_mul2_network_qubo(network)
    verified, message = verify_mul_gf2_4_mul2_network_qubo(encoding)
    if not verified:
      raise AssertionError(message)
    compiled.append({
      "source_model": source,
      "atoms": [
        {
          "left_masks": list(atom.left_masks),
          "right_masks": list(atom.right_masks),
          "output_masks": list(atom.output_masks),
        }
        for atom in network
      ],
      "fast_auxiliary_score": fast.auxiliary_count,
      "fast_score_breakdown": {
        "atom_columns": fast.atom_columns,
        "input_quotient_columns": fast.input_quotient_columns,
        "output_quotient_columns": fast.output_quotient_columns,
      },
      "auxiliaries": encoding.auxiliary_count,
      "variables": encoding.variable_count,
      "maximum_absolute_coefficient": (
        encoding.maximum_absolute_coefficient
      ),
      "output_bases_checked": encoding.output_bases_checked,
      "verification": message,
    })
  payload = {
    "relation": "mul_gf2_4",
    "method": "native-xor-sat-fused-mul2-network",
    "status": result.status,
    "message": result.message,
    "atom_count": args.atoms,
    "models_requested": args.models,
    "models_found": len(result.networks),
    "input_quotient_cap": args.input_quotient_cap,
    "elapsed_seconds": result.elapsed_seconds,
    "sat_variables": result.sat_variables,
    "sat_clauses": result.sat_clauses,
    "native_xor_clauses": result.xor_clauses,
    "fast_scores": [
      {
        "source_model": source,
        "auxiliaries": fast.auxiliary_count,
        "atom_columns": fast.atom_columns,
        "input_quotient_columns": fast.input_quotient_columns,
        "output_quotient_columns": fast.output_quotient_columns,
      }
      for fast, source, _network in ranked
    ],
    "compiled": compiled,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n")
  print(json.dumps({
    "status": result.status,
    "models": len(result.networks),
    "best_fast_score": min(
      (fast.auxiliary_count for fast, _, _ in ranked), default=None
    ),
    "best_compiled_auxiliaries": min(
      (entry["auxiliaries"] for entry in compiled), default=None
    ),
    "elapsed_seconds": result.elapsed_seconds,
  }, sort_keys=True))


if __name__ == "__main__":
  main()
