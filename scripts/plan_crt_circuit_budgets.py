#!/usr/bin/env python3
"""Plan per-prime circuit allowances under a global O(B log B) budget."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
import math
from pathlib import Path
import sys

from sympy import primerange

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.crt_budget import allocate_crt_auxiliary_budget


def covering_primes(target_bits: int, maximum_prime: int) -> tuple[int, ...]:
  candidates = list(primerange(2, maximum_prime + 1))
  selected = []
  coverage = 0.0
  for prime in reversed(candidates):
    selected.append(int(prime))
    coverage += math.log2(prime)
    if coverage >= target_bits:
      return tuple(selected)
  raise ValueError(
    f"primes through {maximum_prime} cover only {coverage:.3f} bits"
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("target_bits", type=int)
  parser.add_argument("--maximum-prime", type=int, default=4000)
  parser.add_argument("--scale", type=float, default=1.0)
  parser.add_argument(
    "--rounding", choices=("ceil", "balanced"), default="ceil"
  )
  parser.add_argument(
    "--moduli",
    type=lambda value: tuple(
      int(item) for item in value.split(",") if item
    ),
    help="explicit coprime moduli instead of the largest primes",
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  moduli = (
    args.moduli
    if args.moduli is not None
    else covering_primes(args.target_bits, args.maximum_prime)
  )
  plan = allocate_crt_auxiliary_budget(
    moduli,
    args.target_bits,
    scale=args.scale,
    rounding=args.rounding,
  )
  payload = {
    "format": "cryptoqubo.crt-circuit-auxiliary-budget",
    **{
      key: value
      for key, value in asdict(plan).items()
      if key != "allocations"
    },
    "modulus_count": len(plan.allocations),
    "maximum_prime": args.maximum_prime,
    "rounding": args.rounding,
    "allocations": [asdict(item) for item in plan.allocations],
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  print(rendered, end="")
  if args.output is not None:
    path = args.output if args.output.is_absolute() else ROOT / args.output
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(rendered, encoding="utf-8")
    temporary.replace(path)


if __name__ == "__main__":
  main()
