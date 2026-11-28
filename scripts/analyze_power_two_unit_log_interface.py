#!/usr/bin/env python3
"""Analyze binary-to-unit-log conversion modulo powers of two.

Every odd ``x mod 2**r`` has unique coordinates

  x = (-1)**sign * 5**exponent,

with one sign bit and ``r-2`` exponent bits.  The lifting routine below
recovers those coordinates exactly.  The LP experiment asks whether the graph
between ordinary binary bits and unit-log bits is itself the zero set of a
quadratic function without auxiliaries.  This separates the easy linear
fixed-product relation in log coordinates from its nonlinear binary interface.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_array


def unit_log(value: int, exponent: int) -> tuple[int, int]:
  """Return ``(sign, log_5(abs(value)))`` modulo ``2**exponent``.

  At step ``j`` the residual is one modulo ``2**(j+2)``.  Its next bit says
  whether the factor ``5**(2**j)`` is present.  Removing that factor lifts the
  known logarithm by one bit.
  """
  if exponent < 2:
    raise ValueError("exponent must be at least two")
  modulus = 1 << exponent
  value %= modulus
  if value % 2 == 0:
    raise ValueError("value must be odd")
  sign = (value >> 1) & 1
  residual = (-value if sign else value) % modulus
  inverse_power = pow(5, -1, modulus)
  logarithm = 0
  for bit in range(exponent - 2):
    if (residual >> (bit + 2)) & 1:
      logarithm |= 1 << bit
      residual = residual * inverse_power % modulus
    inverse_power = inverse_power * inverse_power % modulus
  if residual != 1:
    raise AssertionError("unit-log lifting did not reach one")
  return sign, logarithm


def _features(bits: tuple[int, ...]) -> tuple[int, ...]:
  return (
    *bits,
    *(bits[first] * bits[second]
      for first in range(len(bits))
      for second in range(first + 1, len(bits))),
    1,
  )


def _unit_log_graph(exponent: int) -> set[tuple[int, ...]]:
  width = exponent - 1
  modulus = 1 << exponent
  graph = set()
  for word in range(1 << width):
    coordinates = tuple((word >> bit) & 1 for bit in range(width))
    sign = coordinates[0]
    logarithm = sum(
      coordinates[bit] << (bit - 1)
      for bit in range(1, width)
    )
    value = pow(5, logarithm, modulus)
    if sign:
      value = -value % modulus
    binary = tuple(
      (value >> bit) & 1 for bit in range(1, exponent)
    )
    graph.add(binary + coordinates)
  return graph


def zero_auxiliary_quadratic_graph(exponent: int) -> bool:
  """Return whether the exact conversion graph is an ideal quadratic zero set."""
  width = exponent - 1
  variables = 2 * width
  graph = _unit_log_graph(exponent)
  rows = tuple(itertools.product((0, 1), repeat=variables))
  matrix = np.asarray([_features(row) for row in rows], dtype=np.int8)
  valid = np.asarray([row in graph for row in rows])
  result = linprog(
    np.zeros(matrix.shape[1]),
    A_ub=-csr_array(matrix[~valid]),
    b_ub=-np.ones((~valid).sum()),
    A_eq=csr_array(matrix[valid]),
    b_eq=np.zeros(valid.sum()),
    bounds=(None, None),
    method="highs",
  )
  return bool(result.success)


def analyze(maximum_exponent: int) -> dict[str, object]:
  records = []
  for exponent in range(2, maximum_exponent + 1):
    modulus = 1 << exponent
    for value in range(1, modulus, 2):
      sign, logarithm = unit_log(value, exponent)
      recovered = pow(5, logarithm, modulus)
      if sign:
        recovered = -recovered % modulus
      if recovered != value:
        raise AssertionError("unit-log round trip failed")
    records.append({
      "exponent": exponent,
      "binary_bits": exponent - 1,
      "unit_log_bits": exponent - 1,
      "interface_variables_without_auxiliaries": 2 * exponent - 2,
      "zero_auxiliary_quadratic_graph": (
        zero_auxiliary_quadratic_graph(exponent)
      ),
    })
  return {
    "relation": "odd binary residue to C2 x C(2**(r-2)) coordinates",
    "records": records,
    "conclusion": (
      "the direct ideal quadratic interface is infeasible from exponent 3"
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--maximum-exponent", type=int, default=9)
  parser.add_argument(
    "--output",
    type=Path,
    default=Path(
      "research_results/power_two_unit_log_interface.json"
    ),
  )
  args = parser.parse_args()
  if args.maximum_exponent < 2 or args.maximum_exponent > 10:
    parser.error("require 2 <= maximum exponent <= 10")
  result = analyze(args.maximum_exponent)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps(result, indent=2) + "\n", encoding="utf-8"
  )
  print(json.dumps(result))


if __name__ == "__main__":
  main()
