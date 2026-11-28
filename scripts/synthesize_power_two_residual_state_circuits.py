#!/usr/bin/env python3
"""Synthesize the nonlinear 2-adic inverse state without the affine shell.

For ``x = 1 + 2*a`` modulo ``2**r``, subtract the constant and singleton
finite differences from ``x**-1``.  The remainder is divisible by 64 and
depends on only the lowest ``r-4`` bits of ``a``.  It takes exactly
``2**(r-6)`` values, so its output has only ``r-6`` information bits.

This is a sharper non-online circuit experiment than synthesizing the full
inverse permutation: ABC sees only the proved minimal nonlinear state.  If
the resulting AND/XOR network stayed linear, its gate graph would give the
missing sparse, bounded-coefficient QUBO exposure after adjoining the affine
radix copies.  The truth table is a finite discovery device, not a uniform
construction theorem.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import tempfile
import time

from analyze_power_two_mobius_state_width import nonlinear_state
from synthesize_power_two_inverse_circuits import (
  netlist_metrics,
  yosys_executable,
)


def verilog(exponent: int) -> str:
  input_bits = exponent - 4
  output_bits = exponent - 6
  lines = [
    f"module inverse_state_r{exponent}(input [{input_bits - 1}:0] a, "
    f"output reg [{output_bits - 1}:0] s);",
    "always @* begin",
    "  case (a)",
  ]
  for word in range(1 << input_bits):
    state = nonlinear_state(exponent, word)
    if state >= 1 << output_bits:
      raise AssertionError("nonlinear state exceeded its proved width")
    lines.append(
      f"    {input_bits}'d{word}: s = {output_bits}'d{state};"
    )
  lines.extend((
    f"    default: s = {output_bits}'d0;",
    "  endcase",
    "end",
    "endmodule",
  ))
  return "\n".join(lines) + "\n"


def synthesize(exponent: int, gate_set: str) -> dict[str, object]:
  module = f"inverse_state_r{exponent}"
  input_bits = exponent - 4
  output_bits = exponent - 6
  yosys = yosys_executable()
  with tempfile.TemporaryDirectory(
      prefix=f"cryptoqubo-inverse-state-r{exponent}-"
  ) as raw:
    directory = Path(raw)
    source = directory / "state.v"
    netlist = directory / "state.json"
    source.write_text(verilog(exponent), encoding="utf-8")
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
    "exponent": exponent,
    "input_low_bits": input_bits,
    "output_state_bits": output_bits,
    "truth_table_rows": 1 << input_bits,
    "distinct_states": 1 << output_bits,
    "synthesis_seconds": seconds,
    **netlist_metrics(payload, module, input_bits=input_bits),
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--minimum-exponent", type=int, default=7)
  parser.add_argument("--maximum-exponent", type=int, default=13)
  parser.add_argument("--gate-set", default="AND,XOR")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if not 7 <= args.minimum_exponent <= args.maximum_exponent <= 18:
    parser.error("require 7 <= minimum <= maximum <= 18")
  records = [
    synthesize(exponent, args.gate_set)
    for exponent in range(
      args.minimum_exponent, args.maximum_exponent + 1
    )
  ]
  result = {
    "relation": "minimal nonlinear state of odd inversion modulo 2**r",
    "backend": "Yosys/ABC complete-truth-table logic synthesis",
    "gate_set": args.gate_set,
    "interpretation": (
      "finite non-online upper bounds for exposing only the r-6 state bits"
    ),
    "records": records,
  }
  rendered = json.dumps(result, indent=2) + "\n"
  print(rendered, end="")
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()
