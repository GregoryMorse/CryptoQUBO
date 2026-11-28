#!/usr/bin/env python3
"""Design a fixed-width radix with uniform subset counts modulo p."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def search_uniform_radix(
    modulus: int,
    width: int,
    trials: int,
    seed: int,
    batch_size: int = 64,
):
  words = (
    np.arange(1 << width, dtype=np.uint32)[:, None]
    >> np.arange(width, dtype=np.uint32)[None, :]
  ) & 1
  words = words.astype(np.int16)
  rng = np.random.default_rng(seed)
  best = None
  completed = 0
  while completed < trials:
    count = min(batch_size, trials - completed)
    bases = rng.integers(
      1, modulus, size=(width, count), dtype=np.int32
    )
    residues = (words @ bases) % modulus
    for candidate in range(count):
      counts = np.bincount(
        residues[:, candidate], minlength=modulus
      )
      score = (
        int(counts.min()),
        -int(counts.max()),
        -float(np.var(counts)),
      )
      record = {
        "basis": tuple(map(int, bases[:, candidate])),
        "minimum_representations": int(counts.min()),
        "maximum_representations": int(counts.max()),
        "variance": float(np.var(counts)),
        "trial": completed + candidate,
      }
      if best is None or score > best[0]:
        best = score, record
    completed += count
  return best[1]


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("width", type=int)
  parser.add_argument("--trials", type=int, default=10_000)
  parser.add_argument("--batch-size", type=int, default=64)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  result = {
    "format": "cryptoqubo.uniform-modular-radix.v1",
    "modulus": args.modulus,
    "width": args.width,
    **search_uniform_radix(
      args.modulus, args.width, args.trials, args.seed, args.batch_size
    ),
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
