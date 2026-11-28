#!/usr/bin/env python3
"""Measure the intrinsic state width of dyadic inverse Mobius remainders.

After subtracting the constant and singleton finite differences from
``(1 + 2*u)**-1 mod 2**r``, the nonlinear remainder is divisible by 64.
This script measures its range and checks the observed triangular law for
the stabilized output bits.  It deliberately distinguishes the arithmetic
radix width from the harder question of exposing that radix graph by one
nonnegative quadratic form.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def nonlinear_state(exponent: int, mask: int) -> int:
  modulus = 1 << exponent
  width = exponent - 1
  singleton = tuple(
    (pow(1 + (1 << (index + 1)), -1, modulus) - 1) % modulus
    for index in range(width)
  )
  inverse = pow(1 + 2 * mask, -1, modulus)
  affine = 1 + sum(
    singleton[index]
    for index in range(width) if mask & (1 << index)
  )
  remainder = (inverse - affine) % modulus
  if remainder % 64:
    raise AssertionError("nonlinear inverse remainder lost its factor 64")
  return remainder // 64


def record(exponent: int) -> dict[str, object]:
  state_bits = max(0, exponent - 6)
  values = {
    nonlinear_state(exponent, mask)
    for mask in range(1 << (exponent - 1))
  }
  triangular_layers = []
  for output in range(state_bits):
    # State bit output uses no input above output+2.  Compare its value with
    # that newest relevant bit set to zero and one.  The observed derivative
    # is x0 XOR x1 at every layer.
    newest = output + 2
    prefix_width = newest
    matches = True
    for prefix in range(1 << prefix_width):
      zero = prefix
      one = prefix | (1 << newest)
      derivative = (
        ((nonlinear_state(exponent, zero) >> output) & 1)
        ^ ((nonlinear_state(exponent, one) >> output) & 1)
      )
      expected = (prefix & 1) ^ ((prefix >> 1) & 1)
      if derivative != expected:
        matches = False
        break
    triangular_layers.append(matches)
  return {
    "exponent": exponent,
    "modulus": 1 << exponent,
    "nonlinear_state_bits": state_bits,
    "distinct_nonlinear_states": len(values),
    "complete_state_range": values == set(range(1 << state_bits)),
    "triangular_new_input_derivative": all(triangular_layers),
    "triangular_layers_checked": len(triangular_layers),
    "information_minimum_total_variables": (
      2 * exponent + state_bits
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--minimum-exponent", type=int, default=7)
  parser.add_argument("--maximum-exponent", type=int, default=15)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  records = [
    record(exponent)
    for exponent in range(
      args.minimum_exponent, args.maximum_exponent + 1
    )
  ]
  rendered = json.dumps(records, indent=2) + "\n"
  print(rendered, end="")
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()
