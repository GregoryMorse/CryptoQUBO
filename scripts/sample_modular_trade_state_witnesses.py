#!/usr/bin/env python3
"""Sample diverse full-row states satisfying fixed-quotient trade syndromes."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import random
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.analyze_modular_quotient_trades import (
  _bounded_weights,
  _encode,
  _state_coloring,
)
from scripts.analyze_modular_trade_radices import modular_trade_problem


def sample(modulus: int, state_bits: int, seed: int) -> dict:
  valid_rows, quotient, pairs, trades = modular_trade_problem(modulus)
  quotient_weights = _bounded_weights(modulus - 2)
  quotient_bits = {
    row: _encode(quotient[row], quotient_weights) for row in valid_rows
  }
  residual = tuple(
    edge for edge in trades
    if all(
      sum(quotient_bits[row][bit] for row in edge) % 2 == 0
      for bit in range(len(quotient_weights))
    )
  )
  constrained = _state_coloring(residual, state_bits, phase_seed=seed)
  if constrained is None:
    raise RuntimeError("trade syndrome problem is infeasible")
  rng = random.Random(0x51A7E + int(seed))
  coloring = {
    row: constrained.get(row, rng.randrange(1 << state_bits))
    for row in valid_rows
  }
  coloring[valid_rows[0]] = 0
  for edge in residual:
    syndrome = 0
    for row in edge:
      syndrome ^= coloring[row]
    if syndrome == 0:
      raise AssertionError("sample violates a residual trade")
  return {
    "format": "cryptoqubo.modular-quotient-trade-state-sample.v1",
    "modulus": modulus,
    "state_bits": state_bits,
    "seed": seed,
    "residual_trades": len(residual),
    "state_histogram": {
      str(state): sum(value == state for value in coloring.values())
      for state in range(1 << state_bits)
    },
    "state_witnesses": tuple(
      {
        "semantic_row": row,
        "x": pairs[row][0],
        "y": pairs[row][1],
        "state": coloring[row],
      }
      for row in valid_rows
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--state-bits", type=int, required=True)
  parser.add_argument("--seeds", type=int, nargs="+", required=True)
  parser.add_argument("--output-dir", type=Path, required=True)
  args = parser.parse_args()
  args.output_dir.mkdir(parents=True, exist_ok=True)
  for seed in args.seeds:
    result = sample(int(args.modulus), int(args.state_bits), int(seed))
    path = args.output_dir / f"p{args.modulus}_state{args.state_bits}_s{seed}.json"
    path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
      "path": path.as_posix(),
      "state_histogram": result["state_histogram"],
      "residual_trades": result["residual_trades"],
    }))


if __name__ == "__main__":
  main()
