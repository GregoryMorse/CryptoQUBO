#!/usr/bin/env python3
"""Test the canonical p-adic digit codebook without representative MILP."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  direct_codebook_modular_multiplication_qubo,
  prime_power_hensel_radix,
  synthesize_existential_modular_multiplication_qubo_scipy,
)


def canonical_word(
    value: int,
    prime: int,
    exponent: int,
) -> tuple[int, ...]:
  bits = []
  for _place in range(exponent):
    value, digit = divmod(value, prime)
    bits.extend(
      int(digit == symbol) for symbol in range(1, prime)
    )
  return tuple(bits)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("prime", type=int)
  parser.add_argument("exponent", type=int)
  parser.add_argument("target", type=int)
  parser.add_argument("--max-iterations", type=int, default=100_000)
  parser.add_argument("--scipy-timeout", type=float, default=300.0)
  parser.add_argument("--scipy-only", action="store_true")
  parser.add_argument(
    "--valuation-aux-bits",
    type=int,
    default=0,
    help="fix auxiliary labels to the left p-adic valuation",
  )
  parser.add_argument("--valuation-one-hot", action="store_true")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  modulus = args.prime ** args.exponent
  basis = prime_power_hensel_radix(args.prime, args.exponent)
  problem = ExistentialModularMultiplicationProblem(
    modulus, args.target, basis, basis
  )
  codebook = {
    semantic: (
      canonical_word(semantic[0], args.prime, args.exponent)
      + canonical_word(semantic[1], args.prime, args.exponent)
    )
    for semantic in problem.semantic_groups()
  }
  def valuation(value: int) -> int:
    result = 0
    while value and value % args.prime == 0:
      value //= args.prime
      result += 1
    return result

  auxiliary_codebook = {
    semantic: tuple(
      (
        (1 << valuation(semantic[0]))
        if args.valuation_one_hot else valuation(semantic[0])
      ) >> bit & 1
      for bit in range(args.valuation_aux_bits)
    )
    for semantic in codebook
  }
  if args.scipy_only:
    result = synthesize_existential_modular_multiplication_qubo_scipy(
      problem,
      args.valuation_aux_bits,
      coefficient_bound=None,
      timeout=args.scipy_timeout,
      fixed_codebook=codebook,
      fixed_auxiliary_codebook=auxiliary_codebook,
    )
    method = "fixed-codebook-highs"
  else:
    result = direct_codebook_modular_multiplication_qubo(
      problem,
      codebook,
      auxiliary_codebook,
      max_iterations=args.max_iterations,
    )
    method = "exact-nullspace-perceptron"
    if result.status != "sat":
      result = synthesize_existential_modular_multiplication_qubo_scipy(
        problem,
        args.valuation_aux_bits,
        coefficient_bound=None,
        timeout=args.scipy_timeout,
        fixed_codebook=codebook,
        fixed_auxiliary_codebook=auxiliary_codebook,
      )
      method = "fixed-codebook-highs"

  payload = {
    "search": "canonical-prime-power-digit-codebook",
    "method": method,
    "modulus": modulus,
    "target": args.target % modulus,
    "left_basis": list(basis),
    "right_basis": list(basis),
    "original_bits": problem.n,
    "auxiliary_bits": result.nsubs,
    "status": result.status,
    "message": result.message,
    "coefficients": list(result.coefficients),
    "zero_witnesses": list(result.zero_witnesses),
  }
  serialized = json.dumps(payload, indent=2) + "\n"
  if args.output is None:
    print(serialized, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(serialized, encoding="utf-8")
    print(json.dumps({
      "status": result.status,
      "method": method,
      "coefficient_count": len(result.coefficients),
      "output": str(args.output),
    }))


if __name__ == "__main__":
  main()
