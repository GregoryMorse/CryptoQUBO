#!/usr/bin/env python3
"""Automatically discover the two-row patch in the 3-by-3 m=6 witness."""

from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from compiler.potential_qubo import _row_from_index
from compiler.refinement_cegar_qubo import synthesize_one_bit_refinement_qubo

from discover_multiplication_potential import multiplication_relation


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--patch-radius", type=int, default=2)
  parser.add_argument("--time-limit", type=float, default=300)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  relation = multiplication_relation(3, 3)
  rows = tuple(_row_from_index(index, 12) for index in range(1 << 12))

  def product_column(first: int, second: int) -> tuple[int, ...]:
    return tuple(
      (row[first] & row[3 + second]) if relation(*row) else 0
      for row in rows
    )

  scaffold_products = ((0, 0), (0, 1), (0, 2), (1, 0), (2, 0))
  scaffold = tuple(product_column(*product) for product in scaffold_products)
  seed = product_column(1, 2)

  def progress(_event, data):
    print(json.dumps(data), flush=True)

  result = synthesize_one_bit_refinement_qubo(
    relation,
    12,
    scaffold,
    seed_column=seed,
    maximum_seed_distance=args.patch_radius,
    time_limit=args.time_limit,
    progress=progress,
  )
  changed_rows = []
  if result.refinement_column:
    for row_index, (before, after) in enumerate(zip(seed, result.refinement_column)):
      if before == after:
        continue
      row = rows[row_index]
      changed_rows.append({
        "semantic_row": row_index,
        "first": 4 * row[0] + 2 * row[1] + row[2],
        "second": 4 * row[3] + 2 * row[4] + row[5],
        "product": 32 * row[6] + 16 * row[7] + 8 * row[8]
                   + 4 * row[9] + 2 * row[10] + row[11],
        "from": before,
        "to": after,
      })
  record = {
    "status": result.status,
    "scaffold_products": scaffold_products,
    "seed_product": (1, 2),
    "patch_radius": args.patch_radius,
    "changed_rows": changed_rows,
    "result": asdict(result),
  }
  rendered = json.dumps(record, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered)
    print(args.output)


if __name__ == "__main__":
  main()
