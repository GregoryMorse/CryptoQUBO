#!/usr/bin/env python3
"""Select the best raw square certificates per modulus and total width."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def quality(record: dict) -> tuple[int, int, int]:
  coefficients = tuple(map(int, record["coefficients"]))
  return (
    max(map(abs, coefficients), default=0),
    sum(value != 0 for value in coefficients),
    sum(map(abs, coefficients)),
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("input", type=Path)
  parser.add_argument("output", type=Path)
  parser.add_argument("--modulus", type=int, action="append")
  parser.add_argument("--per-modulus", type=int, default=8)
  args = parser.parse_args()

  wanted = None if args.modulus is None else set(args.modulus)
  grouped: dict[int, list[dict]] = {}
  for line in args.input.read_text(encoding="utf-8").splitlines():
    try:
      record = json.loads(line)
    except json.JSONDecodeError:
      continue
    if (
        record.get("mode") != "square"
        or record.get("status", "sat") != "sat"
        or not record.get("coefficients")
    ):
      continue
    modulus = int(record["modulus"])
    if wanted is not None and modulus not in wanted:
      continue
    grouped.setdefault(modulus, []).append(record)

  selected = []
  for modulus, records in sorted(grouped.items()):
    minimum_width = min(
      len(record["left_basis"]) + len(record["right_basis"])
      for record in records
    )
    frontier = [
      record for record in records
      if len(record["left_basis"]) + len(record["right_basis"])
      == minimum_width
    ]
    selected.extend(sorted(frontier, key=quality)[:args.per_modulus])

  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    "".join(json.dumps(record, separators=(",", ":")) + "\n"
            for record in selected),
    encoding="utf-8",
  )
  print(
    f"moduli={len(grouped)} selected={len(selected)} "
    f"per_modulus={args.per_modulus}"
  )


if __name__ == "__main__":
  main()
