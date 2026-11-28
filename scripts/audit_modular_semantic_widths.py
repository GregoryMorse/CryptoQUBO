#!/usr/bin/env python3
"""Compare cached radix widths with relation-specific information bounds."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache


def bit_width(cardinality: int) -> int:
  return 0 if cardinality <= 1 else (cardinality - 1).bit_length()


def subset_sum_width(cardinality: int, includes_zero: bool) -> int:
  """Information bound accounting for the unavoidable all-zero word."""
  return bit_width(cardinality if includes_zero else cardinality + 1)


def product_support(modulus: int, target: int) -> tuple[int, ...]:
  """Residues x for which x*y=target (mod n) is soluble for some y."""
  target %= modulus
  return tuple(
    residue for residue in range(modulus)
    if target % math.gcd(residue, modulus) == 0
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument(
    "--json", type=Path,
    default=Path("research_results/fixed_modular_qubo/semantic_width_audit.json"),
  )
  parser.add_argument(
    "--text", type=Path,
    default=Path("research_results/fixed_modular_qubo/semantic_width_audit.txt"),
  )
  args = parser.parse_args()
  rows = []
  for (modulus, target, square), entry in sorted(load_modular_cache(args.cache).items()):
    auxiliaries = len(entry[7])
    if square:
      output_support = {value * value % modulus for value in range(modulus)}
      left_bound = subset_sum_width(modulus, True)
      right_bound = subset_sum_width(len(output_support), True)
      left_width = len(entry[2])
      right_width = len(entry[4])
      support_size = [modulus, len(output_support)]
      relation = "square"
    else:
      support = product_support(modulus, target)
      includes_zero = 0 in support
      left_bound = right_bound = subset_sum_width(
        len(support), includes_zero
      )
      left_width = len(entry[2])
      right_width = len(entry[3])
      support_size = [len(support), len(support)]
      relation = f"k={target}"
    radix_variables = left_width + right_width
    lower_bound = left_bound + right_bound
    rows.append({
      "modulus": modulus,
      "target": target,
      "square": square,
      "relation": relation,
      "support_sizes": support_size,
      "current_widths": [left_width, right_width],
      "subset_sum_lower_widths": [left_bound, right_bound],
      "radix_variables": radix_variables,
      "auxiliary_bits": auxiliaries,
      "total_variables": radix_variables + auxiliaries,
      "radix_gap": radix_variables - lower_bound,
      "total_gap": radix_variables + auxiliaries - lower_bound,
      "max_abs_coefficient": max(map(abs, entry[6]), default=0),
    })

  args.json.parent.mkdir(parents=True, exist_ok=True)
  args.json.write_text(json.dumps({
    "format": "cryptoqubo.semantic-radix-width-audit.v1",
    "note": (
      "Bounds are necessary information bounds for zero-offset subset-sum "
      "radices, not existence proofs for affine-cube covers or QUBOs."
    ),
    "rows": rows,
  }, indent=2) + "\n", encoding="utf-8")
  lines = [
    "# Relation-specific radix-width audit",
    "# support=(left,right), current=(left,right), lower=(left,right)",
    "# lower is necessary, not sufficient for a radix cover or ideal QUBO",
  ]
  for row in rows:
    lines.append(
      f"n={row['modulus']} {row['relation']} "
      f"support={tuple(row['support_sizes'])} "
      f"current={tuple(row['current_widths'])}+aux{row['auxiliary_bits']} "
      f"lower={tuple(row['subset_sum_lower_widths'])} "
      f"radix_gap={row['radix_gap']} total_gap={row['total_gap']} "
      f"max|Q|={row['max_abs_coefficient']}"
    )
  args.text.write_text("\n".join(lines) + "\n", encoding="utf-8")
  print(json.dumps({
    "entries": len(rows),
    "positive_radix_gap": sum(row["radix_gap"] > 0 for row in rows),
    "positive_total_gap": sum(row["total_gap"] > 0 for row in rows),
    "json": str(args.json),
    "text": str(args.text),
  }))


if __name__ == "__main__":
  main()
