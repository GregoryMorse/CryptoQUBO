#!/usr/bin/env python3
"""Audit the one-auxiliary trade rule for four-set-bit cutoffs."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
from time import perf_counter

from compiler.trade_qubo import minimum_trade_syndrome_width


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--minimum-bits", type=int, default=5)
  parser.add_argument("--maximum-bits", type=int, default=7)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 4 <= args.minimum_bits <= args.maximum_bits:
    parser.error("require 4 <= minimum-bits <= maximum-bits")
  started = perf_counter()
  audits = []
  total_cross = Counter()
  for bits in range(args.minimum_bits, args.maximum_bits + 1):
    limit = 1 << bits
    rows = []
    cross = Counter()
    for cutoff in range(1, limit):
      if cutoff.bit_count() != 4:
        continue
      positions = tuple(
        position for position in range(bits)
        if (cutoff >> position) & 1
      )
      predicted = (
        positions[1] == positions[0] + 1
        and positions[2] == positions[1] + 1
      )
      coloring = minimum_trade_syndrome_width(
        tuple(value < cutoff for value in range(limit)), bits, 1
      )
      trade_sat = coloring.status == "sat"
      cross[predicted, trade_sat] += 1
      total_cross[predicted, trade_sat] += 1
      rows.append({
        "cutoff": cutoff,
        "binary": f"{cutoff:0{bits}b}",
        "set_bit_positions_lsb_first": list(positions),
        "bottom_three_consecutive": predicted,
        "one_auxiliary_trade_status": coloring.status,
        "hyperedge_count": len(coloring.hyperedges),
        "gaussian_equations": coloring.sat_clauses,
      })
    audits.append({
      "bits": bits,
      "cutoff_count": len(rows),
      "crosscheck": {
        f"predicted_{predicted}_trade_sat_{trade_sat}": count
        for (predicted, trade_sat), count in sorted(cross.items())
      },
      "rows": rows,
    })
  payload = {
    "schema": "binary-prefix-four-set-bit-trade-audit-v1",
    "minimum_bits": args.minimum_bits,
    "maximum_bits": args.maximum_bits,
    "elapsed_seconds": perf_counter() - started,
    "rule": (
      "one auxiliary is trade-feasible iff the three least-significant "
      "set-bit positions are consecutive"
    ),
    "total_crosscheck": {
      f"predicted_{predicted}_trade_sat_{trade_sat}": count
      for (predicted, trade_sat), count in sorted(total_cross.items())
    },
    "audits": audits,
    "warning": (
      "SAT at the trade layer is only a candidate unless accompanied by a "
      "QUBO. Here every predicted-SAT case has the closed-form sparse-run "
      "construction; every UNSAT case is a sound one-auxiliary lower bound."
    ),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
  temporary.replace(args.output)
  print(args.output)


if __name__ == "__main__":
  main()
