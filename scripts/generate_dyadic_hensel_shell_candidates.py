#!/usr/bin/env python3
"""Materialize fixed-codebook children from a Hensel state-shell scan."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.scan_dyadic512_hensel_state_shells import certificate_rows


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("parent", type=Path)
  parser.add_argument("scan", type=Path)
  parser.add_argument("--maximum-local-bound", type=float)
  parser.add_argument("--output-directory", type=Path, required=True)
  args = parser.parse_args()

  parent = json.loads(args.parent.read_text(encoding="utf-8"))
  source_modulus, rows, _carries = certificate_rows(args.parent)
  left = tuple(map(int, parent["left_basis"]))
  right = tuple(map(int, parent["right_basis"]))
  scan = json.loads(args.scan.read_text(encoding="utf-8"))
  args.output_directory.mkdir(parents=True, exist_ok=True)
  emitted = []
  for index, shell in enumerate(scan["feasible"]):
    if (
        args.maximum_local_bound is not None
        and float(shell["maximum_abs_coefficient"])
        > args.maximum_local_bound + 1e-8
    ):
      continue
    lifted = set(map(int, shell["lift_indices"]))
    constant = int(shell["affine_constant"])
    target_mask = int(shell["target_mask"])
    child_left = tuple(
      weight + (source_modulus if coordinate in lifted else 0)
      for coordinate, weight in enumerate(left)
    ) + (source_modulus, source_modulus)
    child_right = tuple(
      weight + (
        source_modulus if len(left) + coordinate in lifted else 0
      )
      for coordinate, weight in enumerate(right)
    ) + (source_modulus,)
    witnesses = {}
    for row_index, row in enumerate(rows):
      state = (target_mask >> row_index) & 1
      old_left = row[:len(left)]
      old_right = row[len(left):]
      for right_high in (0, 1):
        left_equal = right_high ^ constant
        word = (
          old_left + (left_equal, state)
          + old_right + (right_high,)
        )
        x = sum(a * bit for a, bit in zip(child_left, word)) % (
          2 * source_modulus
        )
        y = sum(
          a * bit for a, bit in zip(child_right, word[len(child_left):])
        ) % (2 * source_modulus)
        if x * y % (2 * source_modulus) != 1:
          raise AssertionError("state shell emitted a non-inverse word")
        witnesses[(x, y)] = word
    if len(witnesses) != source_modulus:
      raise AssertionError("state shell does not cover every child unit")
    payload = {
      "format": "cryptoqubo.dyadic-hensel-shell-candidate.v1",
      "relation": "fixed_product",
      "modulus": 2 * source_modulus,
      "target": 1,
      "left_basis": list(child_left),
      "right_basis": list(child_right),
      "original_bits": len(child_left) + len(child_right),
      "auxiliary_bits": 0,
      "source_parent": str(args.parent),
      "source_shell_scan": str(args.scan),
      "shell_index": index,
      "affine_constant": constant,
      "shell_mask": int(shell["shell_mask"]),
      "lift_indices": list(shell["lift_indices"]),
      "local_state_max_abs": float(shell["maximum_abs_coefficient"]),
      "candidate_zero_witnesses": [
        [list(semantic), list(word), []]
        for semantic, word in sorted(witnesses.items())
      ],
    }
    output = args.output_directory / f"shell_{index:03d}_c{constant}.json"
    output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    emitted.append(str(output))
  print(json.dumps({"emitted": len(emitted), "files": emitted}, indent=2))


if __name__ == "__main__":
  main()
