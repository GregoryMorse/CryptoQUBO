#!/usr/bin/env python3
"""Extract exact displacement-polynomial chart channels from a modular leaf."""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
from pathlib import Path


def _solve_square(matrix, rhs):
  size = len(rhs)
  rows = [
    [Fraction(value) for value in matrix[row]] + [Fraction(rhs[row])]
    for row in range(size)
  ]
  for column in range(size):
    pivot = next(
      row for row in range(column, size) if rows[row][column] != 0
    )
    rows[column], rows[pivot] = rows[pivot], rows[column]
    scale = rows[column][column]
    rows[column] = [value / scale for value in rows[column]]
    for row in range(size):
      if row == column:
        continue
      scale = rows[row][column]
      if scale:
        rows[row] = [
          left - scale * right
          for left, right in zip(rows[row], rows[column])
        ]
  return tuple(rows[row][-1] for row in range(size))


def _render(value: Fraction):
  return value.numerator if value.denominator == 1 else (
    f"{value.numerator}/{value.denominator}"
  )


def analyze(payload: dict, channels: int) -> dict:
  result = payload["result"]
  width = (
    int(payload["residue_bits"])
    if "residue_bits" in payload else len(payload["residue_weights"])
  )
  quotient_weights = tuple(map(int, payload["quotient_weights"]))
  quotient_width = len(quotient_weights)
  variable_count = int(result["input_count"]) + int(
    result["auxiliary_count"]
  )
  state = variable_count - 1
  coefficients = tuple(map(int, result["coefficients"]))
  linear = coefficients[1:1 + variable_count]
  position = 1 + variable_count
  pairs = {}
  for first in range(variable_count):
    for second in range(first + 1, variable_count):
      pairs[first, second] = coefficients[position]
      position += 1

  sizes = (width, width, quotient_width)
  starts = (0, width, 2 * width)
  labels = ("x", "y", "q")
  classes = []
  for first_group in range(3):
    for second_group in range(first_group, 3):
      by_column = {}
      for first_offset in range(sizes[first_group]):
        for second_offset in range(sizes[second_group]):
          first = starts[first_group] + first_offset
          second = starts[second_group] + second_offset
          if first >= second:
            continue
          column = first_offset + second_offset
          displacement = second_offset - first_offset
          by_column.setdefault(column, []).append(
            (displacement, pairs[first, second])
          )
      for column, raw_points in sorted(by_column.items()):
        points = sorted(set(raw_points))
        rank = min(channels, len(points))
        matrix = [
          [Fraction(displacement) ** degree for degree in range(rank)]
          for displacement, _value in points[:rank]
        ]
        polynomial = list(_solve_square(
          matrix, [value for _displacement, value in points[:rank]]
        ))
        polynomial.extend(Fraction(0) for _ in range(channels - rank))
        for displacement, value in points:
          predicted = sum(
            coefficient * Fraction(displacement) ** degree
            for degree, coefficient in enumerate(polynomial)
          )
          if predicted != value:
            raise ValueError(
              f"{labels[first_group]}{labels[second_group]} column "
              f"{column} is not a degree-{channels - 1} channel"
            )
        classes.append({
          "families": labels[first_group] + labels[second_group],
          "column": column,
          "polynomial": tuple(_render(value) for value in polynomial),
          "points": tuple((d, value) for d, value in points),
        })

  base_weights = (
    tuple(1 << bit for bit in range(width))
    + tuple(1 << bit for bit in range(width))
    + quotient_weights
  )
  state_weights = tuple(pairs[index, state] for index in range(state))
  arithmetic_boundary = {
    "bias": linear[state],
    "x": state_weights[0] if width else 0,
    "y": state_weights[width] if width else 0,
    "q": state_weights[2 * width] if quotient_width else 0,
  }
  expected = (
    tuple(
      arithmetic_boundary["x"] * weight
      for weight in base_weights[:width]
    )
    + tuple(
      arithmetic_boundary["y"] * weight
      for weight in base_weights[width:2 * width]
    )
    + tuple(
      arithmetic_boundary["q"] * weight
      for weight in base_weights[2 * width:]
    )
  )
  boundary = (
    arithmetic_boundary
    if state_weights == expected else {
      "template": "bit-affine",
      "bias": linear[state],
      "linear": state_weights,
    }
  )
  return {
    "modulus": int(payload["modulus"]),
    "target": int(payload["target"]),
    "residue_bits": width,
    "quotient_weights": quotient_weights,
    "channels": channels,
    "base_bias": int(coefficients[0]),
    "base_linear": tuple(map(int, linear[:state])),
    "boundary": boundary,
    "classes": classes,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("source", type=Path)
  parser.add_argument("--channels", type=int, default=2)
  parser.add_argument(
    "--compact", action="store_true",
    help="omit redundant sampled bit-pair points from the emitted jet",
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.channels < 1:
    raise ValueError("channel count must be positive")
  payload = json.loads(args.source.read_text(encoding="utf-8"))
  result = analyze(payload, int(args.channels))
  if args.compact:
    result["classes"] = tuple(
      {key: value for key, value in item.items() if key != "points"}
      for item in result["classes"]
    )
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
