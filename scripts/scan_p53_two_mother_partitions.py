#!/usr/bin/env python3
"""Exactly scan nontrivial 2+2 mother partitions of p=53 high coordinates."""

from __future__ import annotations

import itertools
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_cyclic_mother_modular_codebook import (
  find_multi_mother_representation,
  least_primitive_root,
)


PAIR_SCAN = (
  ROOT / "research_results" / "fixed_modular_qubo"
  / "cyclic_mother_pairs_p53_20260803.json"
)
OUTPUT = (
  ROOT / "research_results" / "fixed_modular_qubo"
  / "cyclic_two_mother_partitions_p53_20260803.json"
)


def main() -> None:
  prime = 53
  basis = (1, 1, 1, 2, 4, 8, 16, 20)
  generator = least_primitive_root(prime)
  payload = json.loads(PAIR_SCAN.read_text(encoding="utf-8"))
  allowed = {}
  for item in payload["scans"]:
    if item["status"] == "feasible":
      allowed.setdefault(tuple(item["coordinates"]), []).append(item["delta"])

  # Unique perfect matchings of coordinates 3,4,5,7.
  matchings = (
    ((3, 4), (5, 7)),
    ((3, 5), (4, 7)),
    ((3, 7), (4, 5)),
  )
  started = time.time()
  cases = []
  for groups in matchings:
    for first_delta, second_delta in itertools.product(
        allowed[groups[0]], allowed[groups[1]]
    ):
      offsets = ((0, first_delta), (0, second_delta))
      status, words, message = find_multi_mother_representation(
        prime, basis, generator, groups, offsets
      )
      case = {
        "groups": groups,
        "weights": tuple(
          tuple(basis[index] for index in group) for group in groups
        ),
        "offsets": offsets,
        "field_multipliers": tuple(
          tuple(pow(generator, shift, prime) for shift in group_offsets)
          for group_offsets in offsets
        ),
        "status": status,
        "solver_message": message,
      }
      if words is not None:
        # Preserve the exact radix word for every nonzero residue.  This turns
        # a feasible solver status into a directly checkable representation
        # certificate and is still tiny at p=53.
        case["words_by_exponent"] = words
      cases.append(case)
  result = {
    "format": "cryptoqubo.cyclic-two-mother-partition-scan",
    "prime": prime,
    "basis": basis,
    "generator": generator,
    "scope": "all pair-feasible 2+2 partitions of coordinates 3,4,5,7",
    "representation_dimension": {
      "shared_mother_groups": 2,
      "shared_coordinates": 4,
      "free_coordinates": len(basis) - 4,
      "independent_sequence_blocks": 2 + len(basis) - 4,
      "bits_per_sequence_block": (prime - 1) // 2,
      "unconstrained_sequence_bits": (
        (2 + len(basis) - 4) * ((prime - 1) // 2)
      ),
    },
    "cases": cases,
    "summary": {
      "cases": len(cases),
      "feasible": sum(item["status"] == "feasible" for item in cases),
      "unknown": sum(item["status"] == "timeout_or_unknown" for item in cases),
      "elapsed_seconds": time.time() - started,
    },
  }
  OUTPUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(result["summary"], indent=2))
  print(f"wrote {OUTPUT}")


if __name__ == "__main__":
  main()
