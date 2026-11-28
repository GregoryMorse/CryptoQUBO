#!/usr/bin/env python3
"""Price a QUBO-aware two-level circuit for one modular radix codebook."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.modular_logic_synthesis import (
  synthesize_radix_witness_two_level,
)


def basis(text: str) -> tuple[int, ...]:
  return tuple(int(value) for value in text.split(",") if value)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--left-basis", required=True, type=basis)
  parser.add_argument("--right-basis", required=True, type=basis)
  parser.add_argument(
    "--relation",
    choices=("fixed_product", "square"),
    default="fixed_product",
  )
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  result = synthesize_radix_witness_two_level(
    args.modulus,
    args.left_basis,
    args.right_basis,
    relation=args.relation,
    target=args.target if args.relation == "fixed_product" else None,
  )
  payload = {
    "modulus": args.modulus,
    "relation": args.relation,
    "target": result.target,
    "left_basis": args.left_basis,
    "right_basis": args.right_basis,
    "input_bits": result.input_bits,
    "output_bits": result.output_bits,
    "valid_input_assignments": len(result.valid_inputs),
    **asdict(result.cost),
    "output_inverted": result.output_inverted,
    "output_cubes": [
      [cube.literals for cube in cubes] for cubes in result.output_cubes
    ],
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
    print(args.output)


if __name__ == "__main__":
  main()
