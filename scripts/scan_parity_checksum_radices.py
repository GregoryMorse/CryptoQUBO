#!/usr/bin/env python3
"""Exhaust covering radices compatible with the all-ones parity checksum.

For checksum modulus two every nonzero affine coefficient is one, so coverage
is a purely combinatorial radix property and can be decided exactly without a
solver.  A symmetric radix passes when one common parity contains a witness
for every semantic pair ``(x, target/x)``.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import covering_residue_bases
from scripts.search_affine_checksum_codebook import modular_product_semantics


def residue_parities(
    modulus: int, basis: tuple[int, ...]
) -> tuple[frozenset[int], ...]:
  reachable = [set() for _ in range(modulus)]
  for word in itertools.product((0, 1), repeat=len(basis)):
    residue = sum(bit * weight for bit, weight in zip(word, basis)) % modulus
    reachable[residue].add(sum(word) & 1)
  return tuple(map(frozenset, reachable))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("moduli", type=int, nargs="+")
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--width", type=int)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  records = []
  for modulus in args.moduli:
    width = args.width or math.ceil(math.log2(modulus))
    bases = tuple(covering_residue_bases(modulus, width))
    semantics = modular_product_semantics(modulus, args.target)
    started = time.perf_counter()
    hits = []
    for basis in bases:
      reachable = residue_parities(modulus, basis)
      constants = [
        constant for constant in (0, 1)
        if all(
          any(
            (left_parity + right_parity) % 2 == constant
            for left_parity in reachable[left]
            for right_parity in reachable[right]
          )
          for left, right in semantics
        )
      ]
      if constants:
        hits.append({
          "basis": list(basis),
          "checksum_constants": constants,
        })
    records.append({
      "modulus": modulus,
      "target": args.target % modulus,
      "width": width,
      "covering_radices": len(bases),
      "compatible_symmetric_radices": len(hits),
      "runtime_seconds": time.perf_counter() - started,
      "radices": hits,
    })
  result = {
    "format": "cryptoqubo.parity-checksum-radix-scan.v1",
    "checksum_prime": 2,
    "checksum_coefficients": "all ones",
    "records": records,
  }
  rendered = json.dumps(result, indent=2)
  print(rendered)
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered + "\n", encoding="utf-8")


if __name__ == "__main__":
  main()
