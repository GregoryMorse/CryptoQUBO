#!/usr/bin/env python3
"""Optimize the word permutation of one affine inverse-cube codebook."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

from sat_qubo.modular_qubo import (
  find_paired_affine_inverse_codebook,
  find_scaled_affine_inverse_codebook,
  optimize_affine_inverse_permutation_anf,
)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--free-width", type=int)
  parser.add_argument("--paired", action="store_true")
  parser.add_argument("--maximum-binary-fibers", type=int, default=24)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  started = time.perf_counter()
  codebook = find_scaled_affine_inverse_codebook(
    args.modulus, args.free_width
  )
  family = "scaled-self"
  if codebook is None and args.paired:
    codebook = find_paired_affine_inverse_codebook(
      args.modulus, args.free_width
    )
    family = "paired-bounded"
  if codebook is None:
    raise SystemExit("no affine inverse codebook in the requested family")

  optimization = optimize_affine_inverse_permutation_anf(
    codebook,
    maximum_binary_fibers=args.maximum_binary_fibers,
  )
  elapsed = time.perf_counter() - started
  optimized = optimization.codebook
  payload = {
    "modulus": args.modulus,
    "family": family,
    "free_width": optimized.width,
    "left_offset": optimized.left_offset,
    "left_directions": list(optimized.left_directions),
    "right_offset": optimized.right_offset,
    "right_directions": list(optimized.right_directions),
    "binary_fibers": optimization.binary_fibers,
    "tested_permutations": optimization.tested_permutations,
    "best_choice": optimization.best_choice,
    "objective": {
      "max_anf_degree": optimization.max_anf_degree,
      "unique_nonlinear_monomials": (
        optimization.unique_nonlinear_monomials
      ),
      "total_anf_terms": optimization.total_anf_terms,
    },
    "permutation": list(optimized.permutation),
    "anf_supports": [list(support) for support in optimization.anf_supports],
    "elapsed_seconds": elapsed,
    "verified": optimized.verify()[0],
    "scope_note": (
      "exhaustive over inverse pairings of this affine cube; ANF complexity "
      "is not yet a minimum QUBO or minimum circuit result"
    ),
  }
  serialized = json.dumps(payload, indent=2, sort_keys=True) + "\n"
  if args.output is None:
    print(serialized, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(serialized, encoding="utf-8")


if __name__ == "__main__":
  main()
