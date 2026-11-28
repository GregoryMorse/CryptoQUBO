#!/usr/bin/env python3
"""Project CRT counts for quotient leaves with one or two latent state bits."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.crt_tree_multiplication_qubo import plan_crt_tree_multiplication
from compiler.ntt_multiplication_qubo import _bounded_unsigned_weights


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--widths", type=int, nargs="+", default=(1024, 2048, 4096))
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  rows = []
  for product_bits in args.widths:
    factor_bits = (int(product_bits) + 1) // 2
    plan = plan_crt_tree_multiplication(
      factor_bits,
      factor_bits,
      target=(1 << int(product_bits)) - 1,
    )
    quotient_only = sum(
      len(_bounded_unsigned_weights(max(0, prime - 2)))
      for prime in plan.primes
    )
    quotient_and_one_state = quotient_only + len(plan.primes)
    quotient_and_two_states = quotient_only + 2 * len(plan.primes)
    residue_bit_sum = sum(prime.bit_length() for prime in plan.primes)
    base = plan.semantic_variables + plan.tree_variables
    rows.append({
      "product_bits": int(product_bits),
      "primes": len(plan.primes),
      "maximum_prime_bits": plan.leaf_bits,
      "current_exact_variables": plan.estimated_variables,
      "current_leaf_variables": plan.leaf_variables,
      "two_color_target_specific_projection": base + quotient_and_one_state,
      "two_color_leaf_variables": quotient_and_one_state,
      "four_color_target_specific_projection": base + quotient_and_two_states,
      "four_color_leaf_variables": quotient_and_two_states,
      # A deliberately conservative accounting band for canonical range
      # guards, a normalized residue word, and its constant-multiply quotient.
      # It is not an implemented count and is labelled accordingly.
      "normalized_with_four_residue_width_bands_upper_projection": (
        base + quotient_and_two_states + 4 * residue_bit_sum
      ),
    })
  payload = {
    "format": "cryptoqubo.crt-four-color-projection.v1",
    "proved": False,
    "assumption": (
      "every selected prime admits an exact target-one quotient plus one or "
      "two latent state bits, as identified by each projection field"
    ),
    "rows": rows,
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
