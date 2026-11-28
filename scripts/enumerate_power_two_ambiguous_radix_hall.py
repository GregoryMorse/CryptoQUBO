#!/usr/bin/env python3
"""Enumerate all width-11 redundant triples surviving every Hall test."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time

import numpy as np
from scipy.sparse import csr_array
from scipy.sparse.csgraph import maximum_bipartite_matching


SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
  sys.path.insert(0, str(SCRIPTS))
from analyze_power_two_mobius_state_width import nonlinear_state


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  started = time.time()
  states = np.asarray([
    nonlinear_state(11, value) % 32 for value in range(128)
  ], dtype=np.int16)
  extra_bits = np.asarray([
    [(word >> bit) & 1 for bit in range(3)] for word in range(8)
  ], dtype=np.int16)
  extra_words = np.arange(8, dtype=np.int16)

  def candidates(extras: tuple[int, int, int]) -> np.ndarray:
    shifts = extra_bits @ np.asarray(extras, dtype=np.int16)
    return (
      ((states[:, None] - shifts[None, :]) % 32)
      | (extra_words[None, :] << 5)
    )

  def has_matching(words: np.ndarray, difference: int) -> bool:
    inputs = np.arange(128, dtype=np.int16)
    inputs = inputs[inputs < (inputs ^ difference)]
    derivatives = (
      words[inputs, :, None] ^ words[inputs ^ difference, None, :]
    ).reshape(64, 64)
    matrix = csr_array((
      np.ones(4096, dtype=np.int8),
      (np.repeat(np.arange(64), 64), derivatives.ravel()),
    ), shape=(64, 256))
    matching = maximum_bipartite_matching(matrix, perm_type="column")
    return int(np.count_nonzero(matching >= 0)) == 64

  triples = tuple(itertools.combinations_with_replacement(range(32), 3))
  after_64 = tuple(
    extras for extras in triples if has_matching(candidates(extras), 64)
  )
  after_127 = tuple(
    extras for extras in after_64 if has_matching(candidates(extras), 127)
  )
  survivors = list(after_127)
  for difference in range(1, 128):
    if difference in (64, 127):
      continue
    survivors = [
      extras for extras in survivors
      if has_matching(candidates(extras), difference)
    ]
  payload = {
    "format": "cryptoqubo.power-two-ambiguous-radix-hall-enumeration.v1",
    "exponent": 11,
    "fixed_complete_basis_mod_32": [1, 2, 4, 8, 16],
    "triples_tested": len(triples),
    "survivors_after_difference_64": len(after_64),
    "survivors_after_difference_127": len(after_127),
    "survivors_after_all_differences": len(survivors),
    "extra_weight_triples": [list(extras) for extras in survivors],
    "seconds": time.time() - started,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    key: payload[key] for key in (
      "triples_tested", "survivors_after_difference_64",
      "survivors_after_difference_127", "survivors_after_all_differences",
      "seconds",
    )
  }))


if __name__ == "__main__":
  main()
