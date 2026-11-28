#!/usr/bin/env python3
"""Promote only score-improving standalone polished certificates."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache, save_modular_cache
from scripts.generate_qubo_mod_cache import (
  cache_entry_score,
  load_fixed_search_certificate,
  load_fixed_square_search_certificate,
)


def prospective_score(payload: dict) -> tuple:
  mode = payload.get("mode", "product")
  left = payload.get("left_basis", payload.get("input_basis", ()))
  right = payload.get("right_basis", payload.get("output_basis", ()))
  auxiliary = int(payload.get("auxiliary_bits", 0))
  coefficients = tuple(map(int, payload["coefficients"]))
  original = len(left) + len(right)
  magnitudes = tuple(map(abs, coefficients))
  return (
    original + auxiliary,
    auxiliary,
    max(magnitudes, default=0),
    sum(value != 0 for value in coefficients),
    sum(magnitudes),
    max(len(left), len(right)),
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("inputs", type=Path, nargs="+")
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  args = parser.parse_args()
  entries = load_modular_cache(args.cache)
  promoted = []
  for path in args.inputs:
    source = json.loads(path.read_text(encoding="utf-8"))
    payloads = source.get("records", (source,))
    for payload in payloads:
      if payload.get("status") != "sat" or not payload.get("coefficients"):
        continue
      square = payload.get("mode") == "square" or payload.get("relation") == "square"
      modulus = int(payload["modulus"])
      target = -1 if square else int(payload["target"]) % modulus
      key = (modulus, target, square)
      current = entries.get(key)
      if current is not None and prospective_score(payload) >= cache_entry_score(current):
        continue
      additions = (
        load_fixed_square_search_certificate(payload)
        if square else load_fixed_search_certificate(payload)
      )
      candidate = additions.get(key)
      if candidate is None:
        continue
      if current is None or cache_entry_score(candidate) < cache_entry_score(current):
        entries[key] = candidate
        promoted.append({
          "key": key,
          "before": None if current is None else cache_entry_score(current)[:5],
          "after": cache_entry_score(candidate)[:5],
          "source": str(path),
        })
  save_modular_cache(args.cache, entries)
  print(json.dumps({"promoted": promoted, "count": len(promoted)}, indent=2))


if __name__ == "__main__":
  main()
