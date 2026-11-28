#!/usr/bin/env python3
"""Scan every radix-coordinate pair for a possible cyclic mother relation."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_cyclic_mother_modular_codebook import (
  find_tied_representation,
  least_primitive_root,
  parse_ints,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--prime", type=int, default=53)
  parser.add_argument("--basis", default="1,1,1,2,4,8,16,20")
  parser.add_argument("--time-limit", type=float)
  parser.add_argument("--verbose", action="store_true")
  parser.add_argument(
    "--output", type=Path,
    default=ROOT / "research_results" / "fixed_modular_qubo"
    / "cyclic_mother_pairs_p53_20260803.json",
  )
  args = parser.parse_args()
  basis = parse_ints(args.basis)
  if sum(basis) != args.prime:
    raise ValueError("basis weights must sum to the prime")
  generator = least_primitive_root(args.prime)
  started = time.time()
  scans = []
  feasible_count = 0
  for pair in itertools.combinations(range(len(basis)), 2):
    for delta in range(args.prime - 1):
      status, codewords, message = find_tied_representation(
        args.prime, basis, generator, pair, delta, args.time_limit
      )
      item = {
        "coordinates": pair,
        "weights": tuple(basis[index] for index in pair),
        "delta": delta,
        "status": status,
        "solver_message": message,
      }
      scans.append(item)
      if codewords is not None:
        # Pair witnesses are cheap to regenerate and numerous; retaining all
        # 52 codewords per case made this diagnostic artifact needlessly huge.
        feasible_count += 1
        if args.verbose:
          print(
            f"feasible pair={pair} weights={item['weights']} delta={delta}",
            flush=True,
          )
  payload = {
    "format": "cryptoqubo.cyclic-mother-coordinate-pair-scan",
    "prime": args.prime,
    "basis": basis,
    "generator": generator,
    "generator_sweep_redundant": True,
    "scans": scans,
    "summary": {
      "cases": len(scans),
      "feasible": feasible_count,
      "unknown": sum(item["status"] == "timeout_or_unknown" for item in scans),
      "elapsed_seconds": time.time() - started,
    },
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(payload["summary"], indent=2))
  print(f"wrote {args.output}")


if __name__ == "__main__":
  main()
