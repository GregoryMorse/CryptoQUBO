#!/usr/bin/env python3
"""Summarize fixed-basis coefficient polishing for composite product leaves."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path


def factorization(value: int) -> tuple[tuple[int, int], ...]:
  factors = []
  divisor = 2
  while divisor * divisor <= value:
    exponent = 0
    while value % divisor == 0:
      value //= divisor
      exponent += 1
    if exponent:
      factors.append((divisor, exponent))
    divisor += 1 if divisor == 2 else 2
  if value > 1:
    factors.append((value, 1))
  return tuple(factors)


def dyadic_ceiling(value: int) -> int:
  return 1 << max(0, (value - 1).bit_length())


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("directory", type=Path)
  parser.add_argument("--json", type=Path)
  parser.add_argument("--text", type=Path)
  args = parser.parse_args()
  output_json = args.json or args.directory / "summary.json"
  output_text = args.text or args.directory / "summary.txt"

  rows = []
  paths = sorted(args.directory.glob("product_n*_k*_full_lex.json"))
  paths += sorted(args.directory.glob("square_n*_full_lex.json"))
  for path in paths:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if payload.get("status") != "sat" or not payload.get("coefficients"):
      continue
    before = tuple(map(int, payload.get("polish_quality_before", ())))
    after = tuple(map(int, payload.get("polish_quality_after", ())))
    if len(before) != 3 or len(after) != 3:
      continue
    modulus = int(payload["modulus"])
    mode = str(payload.get("mode", "product"))
    factors = factorization(modulus)
    polish = payload.get("polish", {})
    rows.append({
      "modulus": modulus,
      "mode": mode,
      "target": -1 if mode == "square" else int(payload["target"]),
      "factorization": [[prime, exponent] for prime, exponent in factors],
      "prime_power": len(factors) == 1,
      "left_basis": list(map(int, payload["left_basis"])),
      "right_basis": list(map(int, payload["right_basis"])),
      "variables": len(payload["left_basis"]) + len(payload["right_basis"])
                   + int(payload.get("auxiliary_bits", 0)),
      "auxiliary_bits": int(payload.get("auxiliary_bits", 0)),
      "before": list(before),
      "after": list(after),
      "max_q_improvement": before[0] - after[0],
      "dyadic_ceiling": dyadic_ceiling(after[0]),
      "max_abs_optimal_for_fixed_basis": bool(polish.get("max_abs_optimal")),
      "support_optimal_at_fixed_max": bool(polish.get("support_optimal")),
      "l1_optimal_at_fixed_support": bool(polish.get("l1_optimal")),
      "source": path.name,
    })
  rows.sort(key=lambda row: (row["modulus"], row["mode"], row["target"]))

  output_json.parent.mkdir(parents=True, exist_ok=True)
  output_json.write_text(json.dumps({
    "format": "cryptoqubo.composite-coefficient-summary.v1",
    "quality_order": ["variables", "max_abs_coefficient", "nnz", "l1"],
    "scope": "fixed radix pairs; global coefficient optimization only",
    "rows": rows,
  }, indent=2) + "\n", encoding="utf-8")

  lines = [
    "# Composite and prime-power modular coefficient frontier",
    "# priority: variables, max|Q|, nnz, L1",
    "# optimality flags refer to the fixed displayed radix pair, not all bases",
  ]
  for row in rows:
    before = tuple(row["before"])
    after = tuple(row["after"])
    flags = "".join(
      "Y" if row[key] else "N"
      for key in (
        "max_abs_optimal_for_fixed_basis",
        "support_optimal_at_fixed_max",
        "l1_optimal_at_fixed_support",
      )
    )
    factors = "*".join(
      str(prime) if exponent == 1 else f"{prime}^{exponent}"
      for prime, exponent in row["factorization"]
    )
    relation = (
      "square" if row["mode"] == "square" else f"k={row['target']}"
    )
    lines.append(
      f"n={row['modulus']} ({factors}) {relation} "
      f"L={tuple(row['left_basis'])} R={tuple(row['right_basis'])} "
      f"vars={row['variables']} aux={row['auxiliary_bits']} "
      f"quality={before}->{after} dyadic<={row['dyadic_ceiling']} "
      f"proved(max,nnz,L1)={flags}"
    )
  output_text.write_text("\n".join(lines) + "\n", encoding="utf-8")
  print(json.dumps({
    "rows": len(rows),
    "improved_max_q": sum(row["max_q_improvement"] > 0 for row in rows),
    "json": str(output_json),
    "text": str(output_text),
  }))


if __name__ == "__main__":
  main()
