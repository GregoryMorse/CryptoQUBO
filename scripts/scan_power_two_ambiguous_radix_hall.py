#!/usr/bin/env python3
"""Apply exact per-difference Hall filters to ambiguous dyadic state radices."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_array
from scipy.sparse.csgraph import maximum_bipartite_matching


SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
  sys.path.insert(0, str(SCRIPTS))
from analyze_power_two_mobius_state_width import nonlinear_state


DEFAULT_EXTRAS = (
  (16, 16, 16), (1, 2, 4), (3, 6, 12), (5, 10, 20),
  (7, 14, 28), (1, 8, 16), (7, 8, 16), (11, 22, 16),
)


def parse_extras(text: str) -> tuple[int, int, int]:
  result = tuple(int(item) for item in text.split(","))
  if len(result) != 3:
    raise argparse.ArgumentTypeError("extra radix must contain three weights")
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--extras", type=parse_extras, action="append")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  records = []
  for extras in args.extras or DEFAULT_EXTRAS:
    basis = (1, 2, 4, 8, 16, *extras)
    candidates = []
    for value in range(128):
      target = nonlinear_state(11, value) % 32
      candidates.append(tuple(
        output for output in range(256)
        if sum(
          ((output >> bit) & 1) * weight
          for bit, weight in enumerate(basis)
        ) % 32 == target
      ))
    deficient = []
    for difference in range(1, 128):
      pairs = tuple(
        (value, value ^ difference) for value in range(128)
        if value < (value ^ difference)
      )
      rows = []
      columns = []
      for row, (first, second) in enumerate(pairs):
        for first_output in candidates[first]:
          for second_output in candidates[second]:
            rows.append(row)
            columns.append(first_output ^ second_output)
      matrix = csr_array((
        np.ones(len(rows), dtype=np.int8), (rows, columns)
      ), shape=(64, 256))
      size = int(np.count_nonzero(
        maximum_bipartite_matching(matrix, perm_type="column") >= 0
      ))
      if size < 64:
        deficient.append({"input_difference": difference, "matching_size": size})
    records.append({
      "state_basis_mod_32": list(basis),
      "representatives_per_input": sorted(set(map(len, candidates))),
      "status": "passes-all-local-hall-tests" if not deficient else "hall-obstructed",
      "minimum_matching_size": min(
        (item["matching_size"] for item in deficient), default=64
      ),
      "deficient_differences": deficient,
    })
  payload = {
    "format": "cryptoqubo.power-two-ambiguous-radix-hall.v1",
    "exponent": 11,
    "condition": "for each nonzero input difference, the 64 input pairs require distinct output differences",
    "records": records,
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  print(rendered, end="")
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()
