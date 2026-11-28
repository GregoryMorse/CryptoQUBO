#!/usr/bin/env python3
"""Rank omitted valid rows against a satisfiable subset-core QUBO."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import evaluate_qubo
from scripts.search_multiplication_core_cegar import (
  factor_pair_for_row,
  multiplication_rows,
)


def _big_endian_bits(value: int, width: int) -> tuple[int, ...]:
  return tuple((value >> shift) & 1 for shift in reversed(range(width)))


def rank_extension_rows(payload: dict) -> tuple[dict[str, object], ...]:
  """Return hardest omitted true rows for an exact subset certificate."""

  first_bits = int(payload["first_bits"])
  second_bits = int(payload["second_bits"])
  input_count = 2 * (first_bits + second_bits)
  result = payload["result"]
  if result["status"] != "sat" or result.get("encoding") is None:
    raise ValueError("extension ranking needs a satisfiable core certificate")
  encoding = result["encoding"]
  coefficients = tuple(map(int, encoding["coefficients"]))
  auxiliary_count = int(encoding["auxiliary_count"])
  selected = frozenset(map(int, payload["witness_rows"]))
  ranked = []
  for row in multiplication_rows(first_bits, second_bits):
    if row in selected:
      continue
    semantic = _big_endian_bits(row, input_count)
    energies = tuple(
      evaluate_qubo(
        coefficients,
        semantic + _big_endian_bits(label, auxiliary_count),
      )
      for label in range(1 << auxiliary_count)
    )
    ranked.append({
      "row": row,
      "factor_pair": factor_pair_for_row(row, first_bits, second_bits),
      "minimum_energy": min(energies),
      "zero_labels": sum(energy == 0 for energy in energies),
      "energies": energies,
    })
  return tuple(sorted(
    ranked,
    key=lambda item: (
      -int(item["minimum_energy"]),
      int(item["zero_labels"]),
      int(item["row"]),
    ),
  ))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificate", type=Path)
  parser.add_argument("--add", type=int, default=1)
  parser.add_argument(
    "--skip",
    type=int,
    default=0,
    help="skip this many eligible ranked rows before applying --add",
  )
  parser.add_argument(
    "--close-covered",
    action="store_true",
    help=(
      "also add every omitted valid row that already has zero minimum "
      "energy under the certificate; --add then counts genuinely uncovered "
      "positive-energy rows"
    ),
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = json.loads(args.certificate.read_text(encoding="utf-8"))
  ranking = rank_extension_rows(payload)
  uncovered = tuple(
    item for item in ranking if int(item["minimum_energy"]) > 0
  )
  eligible = uncovered if args.close_covered else ranking
  if not 0 <= args.skip <= len(eligible):
    parser.error("--skip is outside the eligible omitted-row population")
  if not 0 <= args.add <= len(eligible) - args.skip:
    parser.error("--add is outside the eligible omitted-row population")
  covered = tuple(
    item for item in ranking if int(item["minimum_energy"]) == 0
  ) if args.close_covered else ()
  selected = eligible[args.skip:args.skip + args.add]
  additions = covered + selected
  witness_rows = tuple(sorted(
    tuple(map(int, payload["witness_rows"]))
    + tuple(int(item["row"]) for item in additions)
  ))
  output = {
    "format": "cryptoqubo.multiplication-core-extension.v1",
    "source": str(args.certificate),
    "first_bits": payload["first_bits"],
    "second_bits": payload["second_bits"],
    "free_bits": payload["free_bits"],
    "witness_rows": witness_rows,
    "added_rows": additions,
    "covered_rows": covered,
    "forced_rows": selected,
    "rank_skip": args.skip,
    "ranking": ranking,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
  print(args.output)


if __name__ == "__main__":
  main()
