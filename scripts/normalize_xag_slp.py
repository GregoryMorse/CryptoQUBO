"""Normalize a NIST XOR/AND/NOT/XNOR SLP into affine XAG masks.

The emitted mask convention matches the published AES29 certificate: bit zero
is the affine constant, bits 1..n are inputs, and later bits are AND outputs.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import re
import sys


def _expand_names(specification: str) -> tuple[str, ...]:
  result = []
  for item in specification.split(","):
    item = item.strip()
    if ":" not in item:
      result.append(item)
      continue
    first, last = item.split(":", 1)
    first_match = re.fullmatch(r"(.*?)(\d+)", first)
    last_match = re.fullmatch(r"(.*?)(\d+)", last)
    if not first_match or not last_match:
      raise ValueError(f"invalid name range {item!r}")
    if first_match.group(1) != last_match.group(1):
      raise ValueError(f"range prefixes differ in {item!r}")
    result.extend(
      f"{first_match.group(1)}{index}"
      for index in range(
        int(first_match.group(2)), int(last_match.group(2)) + 1
      )
    )
  return tuple(result)


def normalize_slp(text: str):
  declarations = {}
  operations = []
  in_slp = False
  for raw_line in text.splitlines():
    line = raw_line.split("#", 1)[0].strip()
    if not line:
      continue
    if line == "begin SLP":
      in_slp = True
      continue
    if line == "end SLP":
      in_slp = False
      continue
    if not in_slp:
      match = re.fullmatch(r"(Inputs|Outputs):\s*(.+)", line)
      if match:
        declarations[match.group(1)] = _expand_names(match.group(2))
      continue
    fields = line.split()
    if len(fields) == 4 and fields[0] in ("XOR", "XNOR", "AND"):
      operations.append(tuple(fields))
    elif len(fields) == 3 and fields[0] == "NOT":
      operations.append(tuple(fields))
    else:
      raise ValueError(f"unsupported SLP instruction {line!r}")

  inputs = declarations["Inputs"]
  outputs = declarations["Outputs"]
  affine = {name: 1 << (index + 1) for index, name in enumerate(inputs)}
  gate_masks = []
  for operation in operations:
    kind, target, first, *rest = operation
    if first not in affine or any(name not in affine for name in rest):
      raise ValueError(f"use before definition in {operation!r}")
    if kind == "AND":
      gate_masks.append((affine[first], affine[rest[0]]))
      affine[target] = 1 << (len(inputs) + len(gate_masks))
    elif kind == "XOR":
      affine[target] = affine[first] ^ affine[rest[0]]
    elif kind == "XNOR":
      affine[target] = affine[first] ^ affine[rest[0]] ^ 1
    else:
      affine[target] = affine[first] ^ 1
  return inputs, outputs, tuple(gate_masks), tuple(affine[x] for x in outputs)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("path", nargs="?", type=Path)
  args = parser.parse_args()
  text = args.path.read_text() if args.path else sys.stdin.read()
  inputs, outputs, gates, output_masks = normalize_slp(text)
  print(f"inputs={inputs!r}")
  print(f"outputs={outputs!r}")
  print("gate_masks=(")
  for left, right in gates:
    print(f"  (0x{left:X}, 0x{right:X}),")
  print(")")
  print("output_masks=(")
  for mask in output_masks:
    print(f"  0x{mask:X},")
  print(")")


if __name__ == "__main__":
  main()
