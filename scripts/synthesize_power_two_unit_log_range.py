#!/usr/bin/env python3
"""Synthesize the missing range predicate for direct unit-log factoring.

For r=2m, unit-log coordinates make the fixed-product relation modulo 2**r
a linear modular-addition constraint.  Congruence becomes ordinary equality
if both decoded odd residues are below 2**m.  This script measures only that
range predicate

    (-1)**s * 5**e mod 2**(2m) < 2**m,

rather than the much stronger full binary-to-unit-log interface.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import tempfile
import time

from synthesize_power_two_inverse_circuits import (
  netlist_metrics,
  yosys_executable,
)


def verilog(factor_bits: int) -> str:
  exponent_bits = 2 * factor_bits - 2
  input_bits = exponent_bits + 1
  modulus = 1 << (2 * factor_bits)
  bound = 1 << factor_bits
  lines = [
    f"module unit_range_m{factor_bits}(input [{input_bits - 1}:0] u, "
    "output reg ok);",
    "always @* begin",
    "  case (u)",
  ]
  for word in range(1 << input_bits):
    sign = word & 1
    exponent = word >> 1
    value = pow(5, exponent, modulus)
    if sign:
      value = (-value) % modulus
    lines.append(
      f"    {input_bits}'d{word}: ok = 1'b{int(value < bound)};"
    )
  lines.extend((
    "    default: ok = 1'b0;",
    "  endcase",
    "end",
    "endmodule",
  ))
  return "\n".join(lines) + "\n"


def synthesize(factor_bits: int, gate_set: str) -> dict[str, object]:
  module = f"unit_range_m{factor_bits}"
  input_bits = 2 * factor_bits - 1
  yosys = yosys_executable()
  with tempfile.TemporaryDirectory(prefix=f"cryptoqubo-range-m{factor_bits}-") as raw:
    directory = Path(raw)
    source = directory / "range.v"
    netlist = directory / "range.json"
    source.write_text(verilog(factor_bits), encoding="utf-8")
    command = (
      f"read_verilog {source.as_posix()}; hierarchy -top {module}; "
      "proc; flatten; memory_map; opt; techmap; opt; "
      f"abc -g {gate_set}; opt_clean; write_json {netlist.as_posix()}"
    )
    started = time.perf_counter()
    completed = subprocess.run(
      [str(yosys), "-q", "-p", command],
      capture_output=True,
      text=True,
      check=False,
    )
    seconds = time.perf_counter() - started
    if completed.returncode:
      raise RuntimeError(completed.stderr + completed.stdout)
    payload = json.loads(netlist.read_text(encoding="utf-8"))
  return {
    "factor_bits": factor_bits,
    "modulus_exponent": 2 * factor_bits,
    "input_unit_log_bits": input_bits,
    "valid_small_odd_values": 1 << (factor_bits - 1),
    "truth_table_rows": 1 << input_bits,
    "seconds": seconds,
    **netlist_metrics(payload, module, input_bits=input_bits),
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--minimum-factor-bits", type=int, default=2)
  parser.add_argument("--maximum-factor-bits", type=int, default=7)
  parser.add_argument("--gate-set", default="AND,XOR")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if not 2 <= args.minimum_factor_bits <= args.maximum_factor_bits <= 9:
    parser.error("require 2 <= minimum <= maximum <= 9")
  records = [
    synthesize(factor_bits, args.gate_set)
    for factor_bits in range(
      args.minimum_factor_bits, args.maximum_factor_bits + 1
    )
  ]
  result = {
    "relation": "unit-log residue lies below the factor bound",
    "payoff_if_linear": (
      "two range predicates plus linear unit-log addition give direct exact "
      "factoring modulo 2**(2m)"
    ),
    "gate_set": args.gate_set,
    "records": records,
  }
  rendered = json.dumps(result, indent=2) + "\n"
  print(rendered, end="")
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()
