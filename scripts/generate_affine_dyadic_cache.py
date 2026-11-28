#!/usr/bin/env python3
"""Generate solver-free affine-offset dyadic unit leaves."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  direct_power_of_two_affine_unit_product_qubo,
  direct_power_of_two_affine_unit_product_qubo_q2,
)
from sat_qubo.majority_radix_qubo import (
  direct_power_two_majority_dag_qubo_r11,
  direct_power_two_majority_dag_qubo_r11_auxfree,
  direct_power_two_majority_dag_qubo_r12,
  direct_power_two_majority_dag_qubo_r12_auxfree,
)

DEFAULT_OUTPUT = ROOT / "sat_qubo/data/qubo_mod_n_eq_k_affine_dyadic.json"
DEFAULT_MAXQ2_OUTPUT = (
  ROOT / "sat_qubo/data/qubo_mod_n_eq_k_affine_dyadic_maxQ2.json"
)


def payload(minimum_exponent=7, maximum_exponent=12, *, maxq2=False):
  entries = []
  for exponent in range(minimum_exponent, maximum_exponent + 1):
    if maxq2 and exponent in (11, 12):
      compiler = (
        direct_power_two_majority_dag_qubo_r11
        if exponent == 11 else direct_power_two_majority_dag_qubo_r12
      )
      problem, encoding = compiler()
    elif not maxq2 and exponent == 11:
      problem, encoding = direct_power_two_majority_dag_qubo_r11_auxfree()
    elif not maxq2 and exponent == 12:
      problem, encoding = direct_power_two_majority_dag_qubo_r12_auxfree()
    else:
      compiler = (
        direct_power_of_two_affine_unit_product_qubo_q2
        if maxq2 else direct_power_of_two_affine_unit_product_qubo
      )
      problem, encoding = compiler(exponent)
    entries.append({
      "modulus": problem.modulus, "target": problem.target,
      "left_offset": problem.left_offset,
      "left_basis": list(problem.left_basis),
      "right_offset": problem.right_offset,
      "right_basis": list(problem.right_basis),
      "variables": problem.n, "auxiliary_bits": encoding.nsubs,
      "max_abs_coefficient": max(map(abs, encoding.coefficients), default=0),
      "nonzero_coefficients": sum(value != 0 for value in encoding.coefficients),
      "coefficients": list(encoding.coefficients),
      "zero_witnesses": [
        [list(semantic), list(original), list(auxiliary)]
        for semantic, original, auxiliary in encoding.zero_witnesses
      ],
      "construction": (
        "affine gauge and exact coefficient repair"
        if maxq2 and exponent in (9, 10)
        else "bounded-fanout majority-DAG compilation"
        if maxq2 and exponent in (11, 12)
        else "coefficient-balanced majority-DAG on existing equal input ports"
        if not maxq2 and exponent in (11,12)
        else "rebased nested-majority DAG"
        if not maxq2 and exponent in (11,12)
        else "fixed-odd-parity affine restriction"
      ),
      "verification": (
        "exhaustive full-cube verification"
        if maxq2 and exponent in (9, 10)
        else "compositional equality/majority-gadget proof"
        if maxq2 and exponent in (11, 12)
        else "compositional equality/majority-gadget proof"
        if not maxq2 and exponent in (11,12)
        else "exact restriction of solver-free nonnegative dyadic leaf"
      ),
    })
  return {
    "format": (
      "cryptoqubo.affine-dyadic-unit-maxq2-cache.v1" if maxq2
      else "cryptoqubo.affine-dyadic-unit-cache.v1"
    ),
    "semantics": (
      "x=left_offset+sum(left_basis[i]*bit[i]); "
      "y=right_offset+sum(right_basis[i]*bit[i]) modulo modulus"
    ),
    "entries": entries,
  }


def summary(data):
  lines = [
    "# Solver-free affine-offset dyadic unit leaves (generated; do not edit)",
    "# x=Lo+L.bits, y=Ro+R.bits; target x*y=1 modulo n",
  ]
  for row in data["entries"]:
    lines.append(
      f"n={row['modulus']} k=1 Lo={row['left_offset']} "
      f"L={tuple(row['left_basis'])} Ro={row['right_offset']} "
      f"R={tuple(row['right_basis'])} vars={row['variables']} "
      f"aux={row['auxiliary_bits']} max|Q|={row['max_abs_coefficient']} "
      f"nnz={row['nonzero_coefficients']}"
    )
  return "\n".join(lines) + "\n"


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--minimum-exponent", type=int, default=7)
  parser.add_argument("--maximum-exponent", type=int, default=12)
  parser.add_argument("--maxq2", action="store_true")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.output is None:
    args.output = DEFAULT_MAXQ2_OUTPUT if args.maxq2 else DEFAULT_OUTPUT
  data = payload(
    args.minimum_exponent, args.maximum_exponent, maxq2=args.maxq2
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  text_path = args.output.with_suffix(".txt")
  temporary = text_path.with_suffix(text_path.suffix + ".tmp")
  temporary.write_text(summary(data), encoding="utf-8")
  temporary.replace(text_path)
  print(f"wrote {len(data['entries'])} affine dyadic leaves to {args.output}")


if __name__ == "__main__":
  main()
