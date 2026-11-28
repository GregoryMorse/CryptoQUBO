#!/usr/bin/env python3
"""Synthesize non-online AIGs for inversion modulo powers of two.

This is the constructive test for the route not covered by the online-state
obstruction.  For each exponent r, the module maps the r-1 free bits of an
odd residue x to the r-1 free bits of x**-1 modulo 2**r.  ABC rewrites the
complete relation into an AND/inverter graph.  Every two-input AND has a
constant-size exact QUBO tile; complemented edges are free gauges.  Bounded
fanout can be restored with equality trees at linear cost, so an O(r)-gate
AIG would immediately imply O(r) variables, O(r) nonzeros, and bounded
coefficients.

The truth table is used only to discover and measure finite circuits.  A
uniform theorem still requires a generator or recurrence for the circuits.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import site
import subprocess
import tempfile
import time


def yosys_executable() -> Path:
  candidates = (
    Path(site.getuserbase()) / "Python314" / "Scripts" / "yowasp-yosys.exe",
    Path(site.getuserbase()) / "Scripts" / "yowasp-yosys.exe",
  )
  for candidate in candidates:
    if candidate.exists():
      return candidate
  raise FileNotFoundError(
    "yowasp-yosys is not installed in the Python user scripts directory"
  )


def verilog(exponent: int) -> str:
  width = exponent - 1
  modulus = 1 << exponent
  lines = [
    f"module inverse_r{exponent}(input [{width - 1}:0] a, "
    f"output reg [{width - 1}:0] y);",
    "always @* begin",
    "  case (a)",
  ]
  for word in range(1 << width):
    odd = 1 + 2 * word
    inverse_word = pow(odd, -1, modulus) >> 1
    lines.append(
      f"    {width}'d{word}: y = {width}'d{inverse_word};"
    )
  lines.extend((
    f"    default: y = {width}'d0;",
    "  endcase",
    "end",
    "endmodule",
  ))
  return "\n".join(lines) + "\n"


def bit_key(bit: object) -> str:
  return json.dumps(bit, sort_keys=True)


def netlist_metrics(
    payload: dict[str, object],
    module_name: str,
    input_bits: int | None = None,
) -> dict[str, object]:
  module = payload["modules"][module_name]
  cells: dict[str, dict[str, object]] = module.get("cells", {})
  histogram = Counter(str(cell["type"]) for cell in cells.values())
  and_types = {"$_AND_", "$_NAND_"}
  xor_types = {"$_XOR_", "$_XNOR_"}
  inverter_types = {"$_NOT_"}
  aig_gates = sum(histogram[cell_type] for cell_type in and_types)
  xor_gates = sum(histogram[cell_type] for cell_type in xor_types)

  drivers: dict[str, str] = {}
  consumers: Counter[str] = Counter()
  for name, cell in cells.items():
    directions = cell.get("port_directions", {})
    for port, bits in cell.get("connections", {}).items():
      direction = directions.get(port)
      for bit in bits:
        key = bit_key(bit)
        if direction == "output":
          drivers[key] = name
        elif direction == "input":
          consumers[key] += 1
  for port in module.get("ports", {}).values():
    if port.get("direction") != "output":
      continue
    for bit in port.get("bits", []):
      consumers[bit_key(bit)] += 1
  maximum_fanout = max(consumers.values(), default=0)
  # A binary equality tree needs f-1 copy nodes for a signal used f times if
  # its defining node itself is allowed fanout one into the tree.  This is a
  # deliberately conservative bounded-fanout estimate.
  equality_tree_nodes = sum(
    max(0, fanout - 1) for fanout in consumers.values()
  )
  if input_bits is None:
    input_bits = exponent_from_name(module_name) - 1
  return {
    "cell_histogram": dict(sorted(histogram.items())),
    "and_inverter_gates": aig_gates,
    "xor_gates": xor_gates,
    "explicit_inverters": sum(
      histogram[cell_type] for cell_type in inverter_types
    ),
    "input_bits": input_bits,
    "raw_qubo_variable_upper_bound": (
      input_bits + aig_gates + 2 * xor_gates
    ),
    "maximum_net_fanout": maximum_fanout,
    "conservative_equality_tree_nodes": equality_tree_nodes,
    "bounded_fanout_qubo_variable_upper_bound": (
      input_bits + aig_gates + 2 * xor_gates + equality_tree_nodes
    ),
    "bounded_fanout_nonzero_upper_bound": (
      6 * aig_gates + 10 * xor_gates + 3 * equality_tree_nodes
    ),
    "coefficient_bound_note": (
      "constant after bounded-fanout routing; each AND and equality tile "
      "has a fixed coefficient alphabet"
    ),
  }


def exponent_from_name(module_name: str) -> int:
  return int(module_name.removeprefix("inverse_r"))


def synthesize(
    exponent: int, yosys: Path, gate_set: str
) -> dict[str, object]:
  module_name = f"inverse_r{exponent}"
  with tempfile.TemporaryDirectory(prefix=f"cryptoqubo-r{exponent}-") as raw:
    directory = Path(raw)
    source = directory / "inverse.v"
    netlist = directory / "inverse.json"
    source.write_text(verilog(exponent), encoding="utf-8")
    command = (
      f"read_verilog {source.as_posix()}; "
      f"hierarchy -top {module_name}; proc; flatten; memory_map; opt; "
      "techmap; opt; "
      f"abc -g {gate_set}; opt_clean; "
      f"write_json {netlist.as_posix()}"
    )
    started = time.perf_counter()
    completed = subprocess.run(
      [str(yosys), "-q", "-p", command],
      check=False,
      capture_output=True,
      text=True,
    )
    seconds = time.perf_counter() - started
    if completed.returncode:
      raise RuntimeError(
        f"Yosys failed for r={exponent}:\n{completed.stderr}\n"
        f"{completed.stdout}"
      )
    payload = json.loads(netlist.read_text(encoding="utf-8"))
  return {
    "exponent": exponent,
    "modulus": 1 << exponent,
    "truth_table_rows": 1 << (exponent - 1),
    "synthesis_seconds": seconds,
    **netlist_metrics(payload, module_name),
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--minimum-exponent", type=int, default=4)
  parser.add_argument("--maximum-exponent", type=int, default=12)
  parser.add_argument("--output", type=Path)
  parser.add_argument("--gate-set", default="AND,XOR")
  args = parser.parse_args()
  if not 3 <= args.minimum_exponent <= args.maximum_exponent <= 16:
    parser.error("require 3 <= minimum <= maximum <= 16")
  yosys = yosys_executable()
  records = [
    synthesize(exponent, yosys, args.gate_set)
    for exponent in range(args.minimum_exponent, args.maximum_exponent + 1)
  ]
  result = {
    "backend": "Yosys/ABC complete-truth-table logic synthesis",
    "gate_set": args.gate_set,
    "yosys": str(yosys),
    "interpretation": (
      "finite non-online circuit upper bounds; linear scaling in these rows "
      "does not by itself provide a uniform constructive theorem"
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
