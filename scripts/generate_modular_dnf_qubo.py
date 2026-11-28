#!/usr/bin/env python3
"""Generate the sparse disjoint-DNF QUBO for a canonical modular graph."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.modular_logic_synthesis import (
  canonical_modular_function,
  compile_disjoint_relation_dnf,
)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument(
    "--relation",
    choices=("fixed_product", "square"),
    default="fixed_product",
  )
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--output", required=True, type=Path)
  args = parser.parse_args()

  bits, values = canonical_modular_function(
    args.modulus,
    relation=args.relation,
    target=args.target if args.relation == "fixed_product" else None,
  )
  rows = tuple(
    input_value | (output_value << bits)
    for input_value, output_value in enumerate(values)
    if output_value is not None
  )
  encoding = compile_disjoint_relation_dnf(rows, 2 * bits)
  payload = {
    "format": "cryptoqubo.disjoint-dnf-qubo",
    "relation": args.relation,
    "modulus": args.modulus,
    "target": (
      args.target % args.modulus
      if args.relation == "fixed_product" else None
    ),
    "input_bits": bits,
    "output_bits": bits,
    "semantic_variables": 2 * bits,
    "auxiliary_variables": encoding.auxiliary_variables,
    "variable_count": encoding.variable_count,
    "maximum_absolute_coefficient": encoding.maximum_absolute_coefficient,
    "nonzero_terms": len(encoding.terms),
    "constant": encoding.constant,
    "satisfying_rows": encoding.satisfying_rows,
    "terms": encoding.terms,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps(payload, separators=(",", ":")) + "\n",
    encoding="utf-8",
  )
  print(json.dumps({
    key: payload[key] for key in (
      "modulus",
      "relation",
      "semantic_variables",
      "auxiliary_variables",
      "variable_count",
      "maximum_absolute_coefficient",
      "nonzero_terms",
    )
  }))


if __name__ == "__main__":
  main()
