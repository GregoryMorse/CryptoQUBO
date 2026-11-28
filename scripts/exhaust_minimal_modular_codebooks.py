#!/usr/bin/env python3
"""Exhaust compact residue bases and codebooks at a fixed bit width.

The left basis is quotiented by unit scaling.  The right basis remains
unquotiented, because scaling the left by ``u`` and the right by ``u^-1`` is
the target-preserving symmetry.  Consequently the resulting basis-pair scan
is complete up to permutation and simultaneous unit scaling.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path
import time

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  covering_residue_bases,
  covering_residue_basis_orbits,
  find_disjoint_cycle_trade,
  find_disjoint_subcube_trade,
  synthesize_existential_modular_multiplication_qubo_scipy,
)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--width", type=int)
  parser.add_argument("--wrap", action="store_true")
  parser.add_argument("--timeout", type=float)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  width = args.width or math.ceil(math.log2(args.modulus))
  all_bases = tuple(covering_residue_bases(
    args.modulus, width, wrap=args.wrap
  ))
  left_bases = covering_residue_basis_orbits(
    args.modulus, width, wrap=args.wrap
  )
  deadline = time.monotonic() + args.timeout if args.timeout else None
  records = []
  tested_codebooks = 0
  cycle_trade_codebooks = 0
  subcube_trade_codebooks = 0
  lp_codebooks = 0
  found = None
  status = "unsat"

  for pair_index, (left, right) in enumerate(itertools.product(
      left_bases, all_bases
  )):
    if deadline is not None and time.monotonic() >= deadline:
      status = "timeout"
      break
    problem = ExistentialModularMultiplicationProblem(
      args.modulus, args.target, left, right
    )
    groups = tuple(sorted(problem.semantic_groups().items()))
    pair_codebooks = math.prod(len(rows) for _semantic, rows in groups)
    pair_status = "unsat"
    for representatives in itertools.product(*(
        rows for _semantic, rows in groups
    )):
      if deadline is not None and time.monotonic() >= deadline:
        pair_status = status = "timeout"
        break
      codebook = {
        groups[index][0]: representatives[index]
        for index in range(len(groups))
      }
      tested_codebooks += 1
      if find_disjoint_cycle_trade(problem, codebook) is not None:
        cycle_trade_codebooks += 1
        continue
      if find_disjoint_subcube_trade(problem, codebook) is not None:
        subcube_trade_codebooks += 1
        continue
      result = synthesize_existential_modular_multiplication_qubo_scipy(
        problem,
        coefficient_bound=None,
        fixed_codebook=codebook,
      )
      lp_codebooks += 1
      if result.coefficients:
        pair_status = status = "sat"
        found = {
          "left_basis": left,
          "right_basis": right,
          "codebook": [
            (semantic, codebook[semantic]) for semantic, _rows in groups
          ],
          "coefficients": result.coefficients,
        }
        break
    records.append({
      "left_basis": left,
      "right_basis": right,
      "codebooks": pair_codebooks,
      "status": pair_status,
    })
    if pair_index % 25 == 0 or pair_status != "unsat":
      print(json.dumps({
        "pair": pair_index + 1,
        "pairs_total": len(left_bases) * len(all_bases),
        "tested_codebooks": tested_codebooks,
        "status": pair_status,
      }), flush=True)
    if pair_status != "unsat":
      break

  payload = {
    "modulus": args.modulus,
    "target": args.target % args.modulus,
    "width": width,
    "wrap": args.wrap,
    "basis_count": len(all_bases),
    "left_unit_orbit_count": len(left_bases),
    "tested_pairs": len(records),
    "tested_codebooks": tested_codebooks,
    "cycle_trade_codebooks": cycle_trade_codebooks,
    "subcube_trade_codebooks": subcube_trade_codebooks,
    "lp_codebooks": lp_codebooks,
    "status": status,
    "found": found,
    "records": records,
  }
  if args.output:
    temporary = args.output.with_suffix(args.output.suffix + ".tmp")
    temporary.write_text(
      json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )
    temporary.replace(args.output)
  print(json.dumps({
    key: value for key, value in payload.items() if key != "records"
  }), flush=True)


if __name__ == "__main__":
  main()
