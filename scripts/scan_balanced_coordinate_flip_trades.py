#!/usr/bin/env python3
"""Scan canonical modular codebooks for balanced coordinate-flip trades."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  find_balanced_coordinate_flip_trade,
)
from scripts.analyze_contextual_patch_radius import _base_codebook


DEFAULT_MODULI = (37, 41, 43, 47, 49, 53, 59, 61, 67, 71, 73, 79, 81)


def scan(
    moduli=DEFAULT_MODULI,
    *,
    cache_path: Path = DEFAULT_MODULAR_CACHE,
    half_sizes=(3,),
):
  cache = load_modular_cache(cache_path)
  records = []
  for modulus in moduli:
    entry = cache.get((int(modulus), 1, False))
    if entry is None or entry[7]:
      records.append({
        "modulus": int(modulus),
        "status": "not_applicable",
        "reason": "missing or auxiliary-bearing target-one catalog leaf",
      })
      continue
    if sum(entry[2]) % modulus or sum(entry[3]) % modulus:
      records.append({
        "modulus": int(modulus),
        "status": "not_applicable",
        "reason": "radix does not realize global complement as negation",
      })
      continue
    problem = ExistentialModularMultiplicationProblem(
      modulus, 1, tuple(entry[2]), tuple(entry[3])
    )
    codebook = _base_codebook(
      problem,
      "complement_reverse_lexicographic",
      "complement_reverse_lexicographic",
    )
    started = time.monotonic()
    trade = find_balanced_coordinate_flip_trade(
      problem, codebook, half_sizes=half_sizes
    )
    elapsed = round(time.monotonic() - started, 6)
    record = {
      "modulus": modulus,
      "status": "found" if trade is not None else "not_found",
      "variable_count": problem.n,
      "semantic_fibers": len(codebook),
      "half_sizes": list(half_sizes),
      "seconds": elapsed,
    }
    if trade is not None:
      difference_sets = {
        tuple(
          index for index, (zero, invalid) in enumerate(
            zip(zero_row, invalid_row)
          ) if zero != invalid
        )
        for zero_row, invalid_row in zip(trade.zero_rows, trade.invalid_rows)
      }
      if len(difference_sets) != 1 or len(next(iter(difference_sets))) != 1:
        raise AssertionError("coordinate-flip trade does not share one toggle")
      record.update({
        "matched_half_size": len(trade.zero_rows) // 2,
        "toggle_coordinate": next(iter(difference_sets))[0],
        "zero_semantics": [
          list(problem.residues(row)) for row in trade.zero_rows
        ],
        "invalid_semantics": [
          list(problem.residues(row)) for row in trade.invalid_rows
        ],
        "zero_rows": [list(row) for row in trade.zero_rows],
        "invalid_rows": [list(row) for row in trade.invalid_rows],
      })
    records.append(record)
  applicable = [record for record in records if record["status"] != "not_applicable"]
  return {
    "analysis": "balanced coordinate-flip trade family scan",
    "base": "complement_reverse_lexicographic on both operands",
    "half_sizes": list(half_sizes),
    "records": records,
    "applicable_moduli": len(applicable),
    "found_moduli": [
      record["modulus"] for record in records if record["status"] == "found"
    ],
    "not_found_moduli": [
      record["modulus"]
      for record in records if record["status"] == "not_found"
    ],
    "scope": (
      "Not-found excludes only this base, half-size, and radix; found is an "
      "exact equal-moment certificate."
    ),
  }


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--moduli", type=int, nargs="+", default=DEFAULT_MODULI)
  parser.add_argument("--half-sizes", type=int, nargs="+", default=(3,))
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  result = scan(
    args.moduli,
    cache_path=args.cache,
    half_sizes=args.half_sizes,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps(result, indent=2) + "\n", encoding="utf-8"
  )
  print(json.dumps({
    "found_moduli": result["found_moduli"],
    "not_found_moduli": result["not_found_moduli"],
    "output": str(args.output),
  }))


if __name__ == "__main__":
  main()
