#!/usr/bin/env python3
"""Enumerate direct threshold coordinates with an ideal quadratic graph.

If a Boolean output ``z`` is selected by the sign of the affine form
``B(x)``, every exact nonnegative quadratic graph penalty must have the form

    Q(x,z) = A(x) + z*B(x).

The required zero set forces ``A(x) = max(0, -B(x))`` on the Boolean cube.
Consequently the coordinate is directly quadratically exposable exactly when
the multilinear expansion of that hinge has degree at most two.  This script
enumerates small primitive integer affine forms and reports whether any such
macro genuinely depends on four or more inputs.  It is a finite library
census, not an unbounded-coefficient classification theorem.
"""

from __future__ import annotations

import argparse
from collections import Counter
from functools import reduce
import itertools
import json
from math import gcd
from pathlib import Path


def mobius(values: list[int], width: int) -> list[int]:
  coefficients = values.copy()
  for bit in range(width):
    coordinate = 1 << bit
    for mask in range(1 << width):
      if mask & coordinate:
        coefficients[mask] -= coefficients[mask ^ coordinate]
  return coefficients


def relevant_variables(table: tuple[int, ...], width: int) -> int:
  return sum(
    any(
      table[mask] != table[mask ^ (1 << bit)]
      for mask in range(1 << width)
    )
    for bit in range(width)
  )


def census(width: int, bound: int) -> dict[str, object]:
  functions: dict[tuple[int, ...], dict[str, object]] = {}
  forms_tested = 0
  for raw in itertools.product(range(-bound, bound + 1), repeat=width + 1):
    constant, *weights = raw
    if not any(weights):
      continue
    divisor = reduce(gcd, map(abs, raw), 0)
    if divisor > 1:
      raw = tuple(value // divisor for value in raw)
      constant, *weights = raw
    values = tuple(
      constant + sum(
        weights[bit] * ((mask >> bit) & 1)
        for bit in range(width)
      )
      for mask in range(1 << width)
    )
    if 0 in values or min(values) > 0 or max(values) < 0:
      continue
    forms_tested += 1
    truth = tuple(int(value < 0) for value in values)
    if truth in functions:
      continue
    hinge = mobius([max(0, -value) for value in values], width)
    degree = max(
      (mask.bit_count() for mask, value in enumerate(hinge) if value),
      default=0,
    )
    if degree > 2:
      continue
    functions[truth] = {
      "affine_form": list(raw),
      "relevant_inputs": relevant_variables(truth, width),
      "ones": sum(truth),
      "hinge_max_abs_coefficient": max(map(abs, hinge), default=0),
    }
  histogram = Counter(
    int(record["relevant_inputs"]) for record in functions.values()
  )
  novel = [
    record for record in functions.values()
    if int(record["relevant_inputs"]) >= 4
  ]
  return {
    "input_width": width,
    "affine_coefficient_bound": bound,
    "mixed_sign_primitive_forms_tested": forms_tested,
    "distinct_quadratic_hinge_functions": len(functions),
    "relevant_input_histogram": {
      str(key): histogram[key] for key in sorted(histogram)
    },
    "four_or_more_input_macros": novel,
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument(
    "--case", action="append", default=[],
    help="WIDTH:BOUND; repeat for several finite censuses",
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  cases = args.case or ["4:4", "5:3", "6:2"]
  records = []
  for item in cases:
    width, bound = map(int, item.split(":"))
    records.append(census(width, bound))
  result = {
    "class": "one-output affine-threshold coordinates",
    "criterion": "the Boolean-cube hinge max(0,-B) has degree <= 2",
    "records": records,
  }
  rendered = json.dumps(result, indent=2) + "\n"
  print(rendered, end="")
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()
