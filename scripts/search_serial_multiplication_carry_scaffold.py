#!/usr/bin/env python3
"""Expose a complete multiplier over its compact serial carry scaffold.

This is deliberately a small-pattern experiment.  The witness functions are
fixed arithmetic carry bits; Gurobi solves only the continuous quadratic
exposure and never chooses a Boolean truth column or a circuit topology.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.multiplication_qubo import (
  serial_multiplication_carry_values,
  serial_multiplication_carry_widths,
)
from compiler.scalable_exposure_qubo import (
  synthesize_fixed_multiplication_witness_qubo,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("first_bits", type=int)
  parser.add_argument("second_bits", type=int)
  parser.add_argument("--time-limit", type=float, default=300)
  parser.add_argument("--separator-time", type=float, default=30)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  widths = serial_multiplication_carry_widths(
    args.first_bits, args.second_bits
  )
  auxiliary_count = sum(widths)
  functions = tuple(
    lambda left, right, index=index: serial_multiplication_carry_values(
      args.first_bits, args.second_bits, left, right
    )[index]
    for index in range(auxiliary_count)
  )
  result = synthesize_fixed_multiplication_witness_qubo(
    args.first_bits,
    args.second_bits,
    functions,
    time_limit=args.time_limit,
    separator_time_limit=args.separator_time,
    progress=lambda event: print(json.dumps(event), flush=True),
  )
  payload = {
    "format": "cryptoqubo.serial-multiplication-carry-scaffold",
    "first_bits": args.first_bits,
    "second_bits": args.second_bits,
    "carry_widths": widths,
    "auxiliary_count": auxiliary_count,
    "result": asdict(result),
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
    print(args.output)


if __name__ == "__main__":
  main()
