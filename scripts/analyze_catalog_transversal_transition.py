#!/usr/bin/env python3
"""Synthesize a partial XAG for a catalog transversal's cyclic transition."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.xag_lut2 import xag_min
from scripts.search_cyclic_shift_transversal import primitive_roots
from scripts.search_p23_compact_maxq2_radices import make_features


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--side", choices=("left", "right"), default="left")
  parser.add_argument("--start-gates", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  catalog = json.loads((ROOT / "sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json")
                       .read_text(encoding="utf-8"))
  entry = next(row for row in catalog["entries"]
               if int(row["modulus"]) == args.modulus)
  left = tuple(map(int, entry["left_basis"]))
  right = tuple(map(int, entry["right_basis"]))
  width = len(left) if args.side == "left" else len(right)
  offset = 0 if args.side == "left" else len(left)
  weights = left if args.side == "left" else right
  bits, features = make_features(len(left) + len(right))
  q = np.asarray(entry["coefficients"], dtype=np.int64)
  zero_rows = np.flatnonzero(features @ q == 0)
  root = primitive_roots(args.modulus)[0]
  ordered = []
  for exponent in range(args.modulus - 1):
    unit = pow(root, exponent, args.modulus)
    target = unit if args.side == "left" else pow(unit, -1, args.modulus)
    matches = []
    for row in zero_rows:
      state = bits[row, offset:offset + width]
      if int(state @ np.asarray(weights)) % args.modulus == target:
        matches.append(tuple(map(int, state)))
    if len(matches) != 1:
      raise RuntimeError(f"semantic {target} has {len(matches)} selected rows")
    ordered.append(matches[0])
  transition = {
    ordered[index]: ordered[(index + 1) % len(ordered)]
    for index in range(len(ordered))
  }

  def care(*state):
    return tuple(map(int, state)) in transition

  functions = tuple(
    (lambda *state, bit=bit: transition.get(tuple(map(int, state)),
                                             (0,) * width)[bit])
    for bit in range(width)
  )
  result = xag_min(
    functions, width, rs=args.start_gates, guided=True,
    use_multixor=True, verbose=True, care=care,
  )
  payload = {
    "modulus": args.modulus, "side": args.side,
    "primitive_root": root, "width": width,
    "states": [list(state) for state in ordered],
    "transition_xag": result,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
