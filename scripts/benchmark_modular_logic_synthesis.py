#!/usr/bin/env python3
"""Benchmark QUBO-aware two-level logic for modular inverse and square maps."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.modular_logic_synthesis import (
  synthesize_modular_two_level,
  synthesize_modular_xag_exact,
)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("moduli", nargs="+", type=int)
  parser.add_argument(
    "--relation",
    choices=("fixed_product", "square", "both"),
    default="both",
  )
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--exact-xag", action="store_true")
  parser.add_argument("--xag-start", type=int, default=0)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  relations = (
    ("fixed_product", "square")
    if args.relation == "both" else (args.relation,)
  )
  rows = []
  for modulus in args.moduli:
    for relation in relations:
      started = perf_counter()
      result = synthesize_modular_two_level(
        modulus,
        relation=relation,
        target=args.target if relation == "fixed_product" else None,
      )
      row = {
        "modulus": modulus,
        "relation": relation,
        "target": result.target,
        "input_bits": result.input_bits,
        "semantic_variables": result.input_bits + result.output_bits,
        # The complete relation graph is a disjoint DNF. Each full minterm is
        # a negative monomial and therefore needs one auxiliary at these
        # widths. This is the simplest guaranteed ideal-QUBO baseline.
        "canonical_disjoint_dnf_auxiliaries": len(result.valid_inputs),
        **asdict(result.cost),
        "espresso_runs": result.espresso_runs,
        "seconds": perf_counter() - started,
        "output_inverted": result.output_inverted,
        "output_cubes": [
          [cube.literals for cube in cubes]
          for cubes in result.output_cubes
        ],
      }
      rows.append(row)
      print(json.dumps({
        key: row[key] for key in (
          "modulus",
          "relation",
          "semantic_variables",
          "canonical_disjoint_dnf_auxiliaries",
          "auxiliary_variables",
          "internal_cube_variables",
          "gate_quadratization_auxiliaries",
          "domain_auxiliaries",
          "distinct_nonlinear_cubes",
          "seconds",
        )
      }), flush=True)
      if args.exact_xag:
        xag_started = perf_counter()
        xag = synthesize_modular_xag_exact(
          modulus,
          relation=relation,
          target=args.target if relation == "fixed_product" else None,
          start_gate_count=args.xag_start,
        )
        xag_row = {
          "modulus": modulus,
          "relation": relation,
          "target": xag.target,
          "construction": "exact-minimum-AND-XAG",
          **asdict(xag),
          "seconds": perf_counter() - xag_started,
        }
        rows.append(xag_row)
        print(json.dumps({
          key: xag_row[key] for key in (
            "modulus",
            "relation",
            "construction",
            "and_gates",
            "circuit_auxiliary_variables",
            "domain_auxiliaries",
            "total_auxiliary_upper_bound",
            "maximum_absolute_circuit_coefficient",
            "circuit_quadratic_terms",
            "seconds",
          )
        }), flush=True)

  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({
      "format": "cryptoqubo.modular-two-level-logic-benchmark",
      "rows": rows,
    }, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
  main()
