#!/usr/bin/env python3
"""Generate structured width-20/21 radix beams from the width-19 frontier."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def spread(rows, limit: int):
  rows = sorted({tuple(map(int, row)) for row in rows})
  if not limit or len(rows) <= limit:
    return rows
  if limit == 1:
    return rows[:1]
  indices = {
    round(index * (len(rows) - 1) / (limit - 1))
    for index in range(limit)
  }
  return [rows[index] for index in sorted(indices)]


def one_digit_extensions(rows, modulus: int = 512):
  return sorted({
    tuple(sorted((*basis, digit)))
    for basis in rows for digit in range(1, modulus)
  })


def atomic_json(path: Path, payload) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--left19", type=Path, required=True)
  parser.add_argument("--right19", type=Path, required=True)
  parser.add_argument("--parent-limit", type=int, default=8)
  parser.add_argument(
    "--child-limit", type=int, default=0,
    help="optional spread limit for each one-digit child family",
  )
  parser.add_argument("--output-dir", type=Path, required=True)
  args = parser.parse_args()
  left10 = spread(json.loads(args.left19.read_text(encoding="utf-8")), args.parent_limit)
  right9 = spread(json.loads(args.right19.read_text(encoding="utf-8")), args.parent_limit)
  left11 = one_digit_extensions(left10)
  right10 = one_digit_extensions(right9)
  if args.child_limit:
    left11 = spread(left11, args.child_limit)
    right10 = spread(right10, args.child_limit)
  outputs = {
    "left10.json": left10,
    "right9.json": right9,
    "left11.json": left11,
    "right10.json": right10,
  }
  for name, rows in outputs.items():
    atomic_json(args.output_dir / name, [list(row) for row in rows])
  print(json.dumps({
    "parent_limit": args.parent_limit,
    "child_limit": args.child_limit,
    "left10": len(left10), "right9": len(right9),
    "left11": len(left11), "right10": len(right10),
    "width20_11x9_pairs": len(left11) * len(right9),
    "width20_10x10_pairs": len(left10) * len(right10),
    "width21_11x10_pairs": len(left11) * len(right10),
  }, indent=2))


if __name__ == "__main__":
  main()
