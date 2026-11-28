#!/usr/bin/env python3
"""Recognize cached modular auxiliary labels as symmetric circuit cuts."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path


def analyze(entry: dict, maximum_arity: int) -> dict:
  left_bits = int(entry["left_bits"])
  right_bits = int(entry["right_bits"])
  width = left_bits + right_bits
  if len(entry.get("auxiliary_one_sets", ())) != 1:
    raise ValueError("the current analyzer requires exactly one auxiliary")
  one_set = {
    tuple(map(int, pair)) for pair in entry["auxiliary_one_sets"][0]
  }
  rows = []
  for left, right, _output in entry["zero_minterms"]:
    bits = tuple((int(left) >> bit) & 1 for bit in range(left_bits))
    bits += tuple((int(right) >> bit) & 1 for bit in range(right_bits))
    rows.append((bits, int((int(left), int(right)) in one_set)))

  matches = []
  minimum_arity = None
  for arity in range(1, min(maximum_arity, width) + 1):
    for selected in itertools.combinations(range(width), arity):
      for phases in range(1 << arity):
        by_weight: dict[int, int] = {}
        consistent = True
        for bits, auxiliary in rows:
          weight = sum(
            bits[index] ^ ((phases >> local) & 1)
            for local, index in enumerate(selected)
          )
          if weight in by_weight and by_weight[weight] != auxiliary:
            consistent = False
            break
          by_weight[weight] = auxiliary
        if not consistent:
          continue
        minimum_arity = arity if minimum_arity is None else minimum_arity
        matches.append({
          "arity": arity,
          "input_indices": list(selected),
          "input_names": [
            f"L{index}" if index < left_bits else f"R{index-left_bits}"
            for index in selected
          ],
          "phase_mask": phases,
          "complemented_inputs": [
            local for local in range(arity) if phases & (1 << local)
          ],
          "observed_weight_values": {
            str(weight): value for weight, value in sorted(by_weight.items())
          },
          "accepted_observed_weights": [
            weight for weight, value in sorted(by_weight.items()) if value
          ],
        })
    if matches:
      break
  return {
    "format": "cryptoqubo.modular-auxiliary-symmetric-cut-audit.v1",
    "scope": (
      "auxiliary agreement on all cached zero representatives; this is a "
      "care-set circuit identity, not an additive QUBO factorization"
    ),
    "modulus": int(entry["modulus"]),
    "target": int(entry.get("target", 1)),
    "radix_variables": width,
    "zero_representatives": len(rows),
    "minimum_symmetric_cut_arity": minimum_arity,
    "matches_at_minimum_arity": len(matches),
    "matches": matches,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("catalog", type=Path)
  parser.add_argument("--modulus", type=int, required=True)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--maximum-arity", type=int, default=6)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  payload = json.loads(args.catalog.read_text(encoding="utf-8"))
  entry = next(
    item for item in payload["entries"]
    if int(item["modulus"]) == args.modulus
    and int(item.get("target", 1)) == args.target
  )
  result = analyze(entry, args.maximum_arity)
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(args.output.suffix + ".tmp")
    temporary.write_text(rendered, encoding="utf-8")
    temporary.replace(args.output)
  print(json.dumps({key: result[key] for key in (
    "modulus", "zero_representatives", "minimum_symmetric_cut_arity",
    "matches_at_minimum_arity",
  )}))


if __name__ == "__main__":
  main()
