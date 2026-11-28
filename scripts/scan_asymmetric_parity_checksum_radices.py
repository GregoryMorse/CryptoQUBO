#!/usr/bin/env python3
"""Exhaust asymmetric radix pairs compatible with one parity checksum."""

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


def parity_counts(modulus: int, basis: tuple[int, ...]):
  counts = [[0, 0] for _ in range(modulus)]
  for word in itertools.product((0, 1), repeat=len(basis)):
    residue = sum(bit * weight for bit, weight in zip(word, basis)) % modulus
    counts[residue][sum(word) & 1] += 1
  return counts


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--width", type=int)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  width = args.width or math.ceil(math.log2(args.modulus))
  bases = tuple(covering_residue_bases(args.modulus, width))
  counts = tuple(parity_counts(args.modulus, basis) for basis in bases)
  semantics = modular_product_semantics(args.modulus, args.target)
  started = time.perf_counter()
  hits = []
  for left_index, left_basis in enumerate(bases):
    left_counts = counts[left_index]
    for right_index in range(left_index, len(bases)):
      right_basis = bases[right_index]
      right_counts = counts[right_index]
      for constant in (0, 1):
        fiber_counts = [
          sum(
            left_counts[left][parity]
            * right_counts[right][(constant - parity) & 1]
            for parity in (0, 1)
          )
          for left, right in semantics
        ]
        if min(fiber_counts) == 0:
          continue
        hits.append({
          "left_basis": list(left_basis),
          "right_basis": list(right_basis),
          "checksum_constant": constant,
          "minimum_candidates_per_fiber": min(fiber_counts),
          "maximum_candidates_per_fiber": max(fiber_counts),
          "total_representative_candidates": sum(fiber_counts),
        })
  hits.sort(key=lambda item: (
    -item["minimum_candidates_per_fiber"],
    -item["total_representative_candidates"],
    item["maximum_candidates_per_fiber"],
    item["left_basis"],
    item["right_basis"],
  ))
  result = {
    "format": "cryptoqubo.asymmetric-parity-checksum-radix-scan.v1",
    "modulus": args.modulus,
    "target": args.target % args.modulus,
    "width": width,
    "covering_radices": len(bases),
    "unordered_radix_pairs": len(bases) * (len(bases) + 1) // 2,
    "compatible_radix_pairs": len(hits),
    "runtime_seconds": time.perf_counter() - started,
    "radix_pairs": hits,
  }
  rendered = json.dumps(result, indent=2)
  print(rendered)
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered + "\n", encoding="utf-8")


if __name__ == "__main__":
  main()
