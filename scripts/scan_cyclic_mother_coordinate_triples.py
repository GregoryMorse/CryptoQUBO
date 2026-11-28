#!/usr/bin/env python3
"""Scan pair-compatible high-coordinate mother triples and quadruples."""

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
  find_offset_representation,
  least_primitive_root,
  parse_ints,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--prime", type=int, default=53)
  parser.add_argument("--basis", default="1,1,1,2,4,8,16,20")
  parser.add_argument("--coordinates", default="3,4,5,6,7")
  parser.add_argument(
    "--pair-scan", type=Path,
    default=ROOT / "research_results" / "fixed_modular_qubo"
    / "cyclic_mother_pairs_p53_20260803.json",
  )
  parser.add_argument(
    "--output", type=Path,
    default=ROOT / "research_results" / "fixed_modular_qubo"
    / "cyclic_mother_triples_p53_20260803.json",
  )
  args = parser.parse_args()
  basis = parse_ints(args.basis)
  coordinates = parse_ints(args.coordinates)
  generator = least_primitive_root(args.prime)
  pair_payload = json.loads(args.pair_scan.read_text(encoding="utf-8"))
  allowed: dict[tuple[int, int], set[int]] = {}
  for item in pair_payload["scans"]:
    if item["status"] == "feasible":
      allowed.setdefault(tuple(item["coordinates"]), set()).add(item["delta"])

  started = time.time()
  def compatible_offsets(group):
    period = args.prime - 1
    if any(pair not in allowed for pair in itertools.combinations(group, 2)):
      return

    def extend(offsets):
      index = len(offsets)
      if index == len(group):
        yield tuple(offsets)
        return
      coordinate = group[index]
      for candidate in sorted(allowed[(group[0], coordinate)]):
        if all(
            (candidate - offsets[previous]) % period
            in allowed[(group[previous], coordinate)]
            for previous in range(1, index)
        ):
          yield from extend((*offsets, candidate))

    yield from extend((0,))

  results = {}
  for size in (3, 4):
    compatible = 0
    feasible = []
    for group in itertools.combinations(coordinates, size):
      for offsets in compatible_offsets(group):
        compatible += 1
        status, _codewords, message = find_offset_representation(
          args.prime, basis, generator, group, offsets
        )
        if status == "feasible":
          feasible.append({
            "coordinates": group,
            "weights": tuple(basis[index] for index in group),
            "offsets": offsets,
            "solver_message": message,
          })
    results[size] = {
      "pair_compatible_offset_cases": compatible,
      "feasible": feasible,
    }
  payload = {
    "format": "cryptoqubo.cyclic-mother-coordinate-triple-scan",
    "prime": args.prime,
    "basis": basis,
    "generator": generator,
    "coordinates_scanned": coordinates,
    "triple_scan": results[3],
    "quadruple_scan": results[4],
    "summary": {
      "triple_pair_compatible": results[3]["pair_compatible_offset_cases"],
      "triple_feasible": len(results[3]["feasible"]),
      "quadruple_pair_compatible": results[4]["pair_compatible_offset_cases"],
      "quadruple_feasible": len(results[4]["feasible"]),
      "elapsed_seconds": time.time() - started,
    },
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(payload["summary"], indent=2))
  print(f"wrote {args.output}")


if __name__ == "__main__":
  main()
