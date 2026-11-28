#!/usr/bin/env python3
"""Export one max-Q=2 catalog entry as a standalone parent certificate."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CATALOG = ROOT / "sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json"


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--catalog", type=Path, default=DEFAULT_CATALOG)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  catalog = json.loads(args.catalog.read_text(encoding="utf-8"))
  entry = next(
    row for row in catalog["entries"]
    if int(row["modulus"]) == args.modulus
    and int(row["target"]) == args.target % args.modulus
    and row["relation"] in {"product", "fixed_product"}
  )
  left = tuple(map(int, entry["left_basis"]))
  right = tuple(map(int, entry["right_basis"]))
  zero_rows = []
  for left_word, right_word, auxiliary in entry["zero_minterms"]:
    if int(auxiliary):
      raise ValueError("parent entry is not auxiliary-free")
    zero_rows.append([
      *((int(left_word) >> bit) & 1 for bit in range(len(left))),
      *((int(right_word) >> bit) & 1 for bit in range(len(right))),
    ])
  payload = {
    "format": "cryptoqubo.maxq2-catalog-parent.v1",
    "status": "sat",
    "modulus": args.modulus,
    "target": args.target % args.modulus,
    "left_basis": list(left),
    "right_basis": list(right),
    "coefficients": list(map(int, entry["coefficients"])),
    "zero_rows": zero_rows,
    "source_catalog": str(args.catalog),
    "source": entry.get("source"),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "output": str(args.output),
    "modulus": args.modulus,
    "variables": len(left) + len(right),
    "zero_rows": len(zero_rows),
  }, indent=2))


if __name__ == "__main__":
  main()
