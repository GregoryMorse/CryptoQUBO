#!/usr/bin/env python3
"""Search rank-one GF(2^4) multiplier circuits by compiled QUBO cost."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from compiler.bilinear_xag_qubo import (
  compile_mul_gf2_4_bilinear_qubo,
  score_mul_gf2_4_bilinear_decomposition,
  search_mul_gf2_4_bilinear_decompositions,
  verify_mul_gf2_4_bilinear_qubo,
)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--products", type=int, default=9)
  parser.add_argument("--models", type=int, default=1)
  parser.add_argument(
    "--compile-top",
    type=int,
    default=5,
    help="fully compile and verify only this many best fast-scored models",
  )
  parser.add_argument(
    "--backend",
    choices=("cadical", "cryptominisat"),
    default="cadical",
  )
  parser.add_argument(
    "--input-quotient-cap",
    type=int,
    default=None,
    help=(
      "cap the distinct positive-form input parity quotient bits; six is "
      "necessary for a nine-product circuit to beat the 20-auxiliary atom "
      "construction if four output quotients are still required"
    ),
  )
  parser.add_argument(
    "--output",
    type=Path,
    default=Path(
      "research_results/atom_qubo/mul-gf2-4-bilinear-search.json"
    ),
  )
  args = parser.parse_args()
  if args.compile_top < 0:
    parser.error("--compile-top must be nonnegative")

  result = search_mul_gf2_4_bilinear_decompositions(
    product_count=args.products,
    maximum_models=args.models,
    backend=args.backend,
    maximum_input_quotients=args.input_quotient_cap,
  )
  scored = sorted(
    [(
      score_mul_gf2_4_bilinear_decomposition(decomposition),
      index,
      decomposition,
    ) for index, decomposition in enumerate(result.decompositions)],
    key=lambda item: (
      item[0].auxiliary_count,
      item[0].input_quotient_columns,
      item[0].output_quotient_columns,
      item[1],
    ),
  )
  compiled = []
  for fast_cost, source_index, decomposition in scored[:args.compile_top]:
    encoding = compile_mul_gf2_4_bilinear_qubo(decomposition)
    verified, message = verify_mul_gf2_4_bilinear_qubo(encoding)
    if not verified:
      raise AssertionError(message)
    compiled.append({
      "products": [
        {
          "left_mask": product.left_mask,
          "right_mask": product.right_mask,
          "output_mask": product.output_mask,
        }
        for product in decomposition
      ],
      "source_model": source_index,
      "fast_auxiliary_score": fast_cost.auxiliary_count,
      "fast_score_breakdown": {
        "product_columns": fast_cost.product_columns,
        "input_quotient_columns": fast_cost.input_quotient_columns,
        "output_quotient_columns": fast_cost.output_quotient_columns,
      },
      "auxiliaries": encoding.auxiliary_count,
      "variables": encoding.variable_count,
      "input_parity_relations": encoding.input_parity_count,
      "output_bases_checked": encoding.output_bases_checked,
      "maximum_absolute_coefficient": (
        encoding.maximum_absolute_coefficient
      ),
      "verification": message,
    })
  payload = {
    "relation": "mul_gf2_4",
    "method": "qubo-aware-bilinear-xor-sat",
    "status": result.status,
    "message": result.message,
    "products": args.products,
    "models_requested": args.models,
    "models_found": len(result.decompositions),
    "backend": args.backend,
    "input_quotient_cap": args.input_quotient_cap,
    "elapsed_seconds": result.elapsed_seconds,
    "sat_variables": result.sat_variables,
    "sat_clauses": result.sat_clauses,
    "native_xor_clauses": result.xor_clauses,
    "compiled": compiled,
    "fast_scores": [
      {
        "source_model": source_index,
        "auxiliaries": cost.auxiliary_count,
        "product_columns": cost.product_columns,
        "input_quotient_columns": cost.input_quotient_columns,
        "output_quotient_columns": cost.output_quotient_columns,
      }
      for cost, source_index, _decomposition in scored
    ],
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n")
  print(json.dumps({
    "status": result.status,
    "models": len(result.decompositions),
    "best_auxiliaries": min(
      (entry["auxiliaries"] for entry in compiled), default=None
    ),
    "elapsed_seconds": result.elapsed_seconds,
  }, sort_keys=True))


if __name__ == "__main__":
  main()
