#!/usr/bin/env python3
"""Filter arithmetic-boundary chambers through exact state Farkas nogoods."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import _lifted_bits


def semantic_left_position(modulus: int) -> tuple[dict[int, int], int]:
  width = (modulus - 1).bit_length()
  bits = _lifted_bits(2 * width)
  mapping = {}
  for semantic, row in enumerate(bits):
    left = sum(int(bit) << index for index, bit in enumerate(row[:width]))
    right = sum(int(bit) << index for index, bit in enumerate(row[width:]))
    if 0 < left < modulus and 0 < right < modulus and left * right % modulus == 1:
      mapping[semantic] = left - 1
  return mapping, min(mapping)


def filter_masks(
    modulus: int, masks: tuple[int, ...], conflicts: tuple[dict, ...],
) -> tuple[int, ...]:
  position, first_semantic = semantic_left_position(modulus)
  first_bit = position[first_semantic]
  survivors = [mask for mask in masks if not ((mask >> first_bit) & 1)]
  for conflict in conflicts:
    choices = tuple((position[int(row)], int(bit)) for row, bit in conflict["choices"])
    survivors = [
      mask for mask in survivors
      if not all(((mask >> index) & 1) == bit for index, bit in choices)
    ]
  return tuple(survivors)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("chambers", type=Path)
  parser.add_argument("conflicts", type=Path, nargs="+")
  parser.add_argument("--output", type=Path)
  parser.add_argument(
    "--state-source-dir", type=Path,
    help="emit one complete fixed-state source for every surviving chamber",
  )
  args = parser.parse_args()
  chamber_payload = json.loads(args.chambers.read_text())
  modulus = int(chamber_payload["modulus"])
  masks = tuple(int(value, 16) for value in chamber_payload["state_masks_hex"])
  unique_conflicts = {}
  for path in args.conflicts:
    payload = json.loads(path.read_text())
    if int(payload["modulus"]) != modulus:
      raise ValueError(f"conflict source {path} has the wrong modulus")
    for conflict in payload.get("refinement_conflict_details", ()):
      key = tuple(sorted(tuple(map(int, choice)) for choice in conflict["choices"]))
      unique_conflicts[key] = conflict
  conflicts = tuple(unique_conflicts.values())
  survivors = filter_masks(modulus, masks, conflicts)
  payload = {
    "format": "cryptoqubo.filtered-modular-boundary-chambers.v1",
    "modulus": modulus,
    "chamber_source": args.chambers.as_posix(),
    "conflict_sources": tuple(path.as_posix() for path in args.conflicts),
    "input_chambers": len(masks),
    "complement_canonical_chambers": len(masks) // 2,
    "unique_exact_nogoods": len(conflicts),
    "surviving_chambers": len(survivors),
    "state_masks_hex": tuple(hex(mask) for mask in survivors),
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  if args.state_source_dir is not None:
    args.state_source_dir.mkdir(parents=True, exist_ok=True)
    for index, mask in enumerate(survivors):
      state_source = {
        "format": "cryptoqubo.modular-boundary-chamber-state.v1",
        "modulus": modulus,
        "chamber_index": index,
        "state_mask_hex": hex(mask),
        "state_witnesses": tuple(
          (left, pow(left, -1, modulus), (mask >> (left - 1)) & 1)
          for left in range(1, modulus)
        ),
      }
      (args.state_source_dir / f"chamber_{index:04d}.json").write_text(
        json.dumps(state_source, indent=2) + "\n", encoding="utf-8"
      )
  print(json.dumps({
    key: payload[key] for key in (
      "modulus", "input_chambers", "complement_canonical_chambers",
      "unique_exact_nogoods", "surviving_chambers",
    )
  }))


if __name__ == "__main__":
  main()
