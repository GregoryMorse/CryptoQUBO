#!/usr/bin/env python3
"""Enumerate solver-free affine inverse-cube codebooks for odd primes.

The search is intentionally narrower than arbitrary radix/codebook synthesis.
It asks whether the full Boolean cube of one bounded affine radix is carried
to the full cube of another by multiplicative inversion, including duplicate
residue multiplicities.  A match constructs the joint codebook and word
permutation directly; it does not yet prove quadratic exposure of that
permutation.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import time

from sat_qubo.modular_qubo import (
  find_factored_affine_inverse_codebook,
  find_paired_affine_inverse_codebook,
  find_scaled_affine_inverse_codebook,
)


def is_prime(value: int) -> bool:
  if value < 2:
    return False
  return all(
    value % divisor
    for divisor in range(2, math.isqrt(value) + 1)
  )


def record(codebook, elapsed: float, family: str) -> dict:
  if codebook is None:
    return {
      "status": "no-match-in-enumerated-family",
      "family": family,
      "elapsed_seconds": elapsed,
    }
  verified, message = codebook.verify()
  if not verified:
    raise AssertionError(message)
  return {
    "status": "match",
    "family": family,
    "elapsed_seconds": elapsed,
    "free_width": codebook.width,
    "left_offset": codebook.left_offset,
    "left_directions": list(codebook.left_directions),
    "right_offset": codebook.right_offset,
    "right_directions": list(codebook.right_directions),
    "permutation": list(codebook.permutation),
    "cube_rows": codebook.size,
    "semantic_pairs": codebook.modulus - 1,
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--minimum", type=int, default=3)
  parser.add_argument("--maximum", type=int, default=127)
  parser.add_argument(
    "--paired",
    action="store_true",
    help=(
      "after the fast scaled-self scan, enumerate independently based right "
      "cubes and arbitrary nonzero right offsets"
    ),
  )
  parser.add_argument(
    "--factor-right",
    action="store_true",
    help=(
      "factor the inverse histogram over every right affine cube; this is "
      "exactly stronger and usually faster than --paired"
    ),
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.minimum > args.maximum:
    raise ValueError("minimum must not exceed maximum")

  results: dict[str, dict] = {}
  for modulus in range(max(3, args.minimum), args.maximum + 1):
    if modulus == 2 or not is_prime(modulus):
      continue
    started = time.perf_counter()
    if args.factor_right:
      codebook = find_factored_affine_inverse_codebook(modulus)
      family = "bounded-left/factored-right"
    else:
      codebook = find_scaled_affine_inverse_codebook(modulus)
      family = "scaled-self"
    if codebook is None and args.paired and not args.factor_right:
      codebook = find_paired_affine_inverse_codebook(modulus)
      family = "paired-bounded"
    results[str(modulus)] = record(
      codebook, time.perf_counter() - started, family
    )
    print(
      modulus,
      results[str(modulus)]["status"],
      results[str(modulus)].get("left_directions", ""),
      flush=True,
    )

  payload = {
    "search": "affine-inverse-cube",
    "minimum": args.minimum,
    "maximum": args.maximum,
    "paired_fallback": args.paired,
    "factor_right": args.factor_right,
    "results": results,
  }
  serialized = json.dumps(payload, indent=2, sort_keys=True) + "\n"
  if args.output is None:
    print(serialized, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(serialized, encoding="utf-8")


if __name__ == "__main__":
  main()
