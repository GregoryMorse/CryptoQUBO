#!/usr/bin/env python3
"""Find a two-bit GF(2)-linear exponent state for one modular leaf."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import sys


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--primitive-root", type=int, required=True)
  parser.add_argument("--exponent-offset", type=int, default=0)
  parser.add_argument("--time-limit", type=float, default=30.0)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  width = (args.modulus - 2).bit_length()
  search = Path(__file__).with_name("search_modular_quotient_leaf_qubo.py")
  tested = 0
  for first in range(1, 1 << width):
    for second in range(first + 1, 1 << width):
      command = [
        sys.executable,
        str(search),
        str(args.modulus),
        "--witness", "both",
        "--primitive-root", str(args.primitive_root),
        "--exponent-offset", str(args.exponent_offset),
        "--exponent-linear-masks", f"{first},{second}",
        "--canonical-binary",
        "--ignore-out-of-range",
        "--time-limit", str(args.time_limit),
        "--maximum-iterations", "3000",
        "--cut-batch-size", "65536",
        "--summary-only",
      ]
      completed = subprocess.run(
        command,
        check=True,
        capture_output=True,
        text=True,
      )
      summary = json.loads(completed.stdout.strip().splitlines()[-1])
      tested += 1
      if summary["status"] != "sat":
        continue
      if args.output is not None:
        command.extend(("--output", str(args.output)))
        subprocess.run(command, check=True)
      print(json.dumps({
        "modulus": args.modulus,
        "primitive_root": args.primitive_root,
        "exponent_offset": args.exponent_offset,
        "linear_masks": (first, second),
        "tested": tested,
        "status": "sat",
      }), flush=True)
      return
  print(json.dumps({
    "modulus": args.modulus,
    "primitive_root": args.primitive_root,
    "exponent_offset": args.exponent_offset,
    "tested": tested,
    "status": "infeasible_within_linear_pair_family",
  }), flush=True)


if __name__ == "__main__":
  main()
