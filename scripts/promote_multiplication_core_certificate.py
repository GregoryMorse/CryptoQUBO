#!/usr/bin/env python3
"""Promote an exact multiplication core by adding already exposed true rows.

An exact subset certificate can expose valid multiplication rows that were not
part of its synthesis core.  Adding every such zero-energy row is a proof-only
operation: the QUBO and its auxiliary functions remain unchanged.
"""

from __future__ import annotations

import argparse
import copy
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.rank_multiplication_core_extensions import rank_extension_rows
from scripts.search_multiplication_core_cegar import factor_pair_for_row


def promote_certificate(payload: dict, source: str | None = None) -> dict:
  """Return the same exact QUBO with every free zero-energy true row claimed."""

  result = payload.get("result", {})
  if result.get("status") != "sat" or result.get("encoding") is None:
    raise ValueError("promotion needs an exact SAT core certificate")
  ranking = rank_extension_rows(payload)
  covered = tuple(
    int(item["row"])
    for item in ranking
    if int(item["minimum_energy"]) == 0
  )
  promoted = copy.deepcopy(payload)
  original_rows = tuple(sorted(map(int, payload["witness_rows"])))
  witness_rows = tuple(sorted(original_rows + covered))
  first_bits = int(payload["first_bits"])
  second_bits = int(payload["second_bits"])
  promoted["core_size"] = len(witness_rows)
  promoted["witness_rows"] = witness_rows
  promoted["factor_pairs"] = tuple(
    factor_pair_for_row(row, first_bits, second_bits)
    for row in witness_rows
  )
  promoted["promotion"] = {
    "source": source,
    "original_core_size": len(original_rows),
    "covered_rows_added": covered,
    "covered_row_count": len(covered),
    "proof": (
      "Each added row is a valid multiplication row whose minimum over all "
      "auxiliary labels is exactly zero under the unchanged exact QUBO."
    ),
  }
  return promoted


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificate", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = json.loads(args.certificate.read_text(encoding="utf-8"))
  promoted = promote_certificate(payload, str(args.certificate))
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(promoted, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    "output": str(args.output),
    "original_core_size": promoted["promotion"]["original_core_size"],
    "covered_row_count": promoted["promotion"]["covered_row_count"],
    "promoted_core_size": promoted["core_size"],
  }))


if __name__ == "__main__":
  main()
