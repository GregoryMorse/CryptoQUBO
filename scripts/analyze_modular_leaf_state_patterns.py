#!/usr/bin/env python3
"""Compare synthesized latent leaf states with simple arithmetic features."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def _primitive_roots(prime: int) -> tuple[int, ...]:
  result = []
  for candidate in range(2, prime):
    if len({pow(candidate, exponent, prime) for exponent in range(prime - 1)}) == prime - 1:
      result.append(candidate)
  return tuple(result)


def _errors(actual: tuple[int, ...], predicted: tuple[int, ...]) -> int:
  direct = sum(left != right for left, right in zip(actual, predicted))
  return min(direct, len(actual) - direct)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "paths", type=Path, nargs="+",
    help="exact quotient/state certificates to analyze",
  )
  args = parser.parse_args()
  for path in args.paths:
    payload = json.loads(path.read_text(encoding="utf-8"))
    result = payload.get("result") or {}
    if result.get("status") != "sat" or payload.get("state_bits") != 1:
      print(f"{path}: skipped (not an exact one-state certificate)")
      continue
    prime = int(payload["modulus"])
    rows = tuple(tuple(map(int, row)) for row in payload["color_witnesses"])
    width = (prime - 1).bit_length()
    actual = tuple(color for _left, _right, color in rows)

    bit_rows = []
    for left, right, _color in rows:
      quotient = (left * right - 1) // prime
      bit_rows.append(tuple(
        ((value >> bit) & 1)
        for value in (left, right, quotient)
        for bit in range(width)
      ))
    best_parity = (len(rows), 0)
    for mask in range(1, 1 << (3 * width)):
      predicted = tuple(
        sum(bit for index, bit in enumerate(bits) if (mask >> index) & 1) & 1
        for bits in bit_rows
      )
      best_parity = min(best_parity, (_errors(actual, predicted), mask))

    candidates: list[tuple[int, str]] = []
    for value_index, name in enumerate(("x", "inverse", "quotient")):
      values = tuple(
        (left, right, (left * right - 1) // prime)[value_index]
        for left, right, _color in rows
      )
      for threshold in range(1, max(values) + 1):
        predicted = tuple(int(value >= threshold) for value in values)
        candidates.append((_errors(actual, predicted), f"{name}>={threshold}"))
    comparisons = {
      "x<inverse": tuple(int(left < right) for left, right, _ in rows),
      "x+inverse>=p": tuple(int(left + right >= prime) for left, right, _ in rows),
      "quadratic-character": tuple(
        int(pow(left, (prime - 1) // 2, prime) == prime - 1)
        for left, _right, _ in rows
      ),
    }
    candidates.extend(
      (_errors(actual, predicted), name)
      for name, predicted in comparisons.items()
    )
    for root in _primitive_roots(prime):
      logarithms = {
        pow(root, exponent, prime): exponent
        for exponent in range(prime - 1)
      }
      for offset in range(prime - 1):
        coded = tuple((logarithms[left] + offset) % (prime - 1)
                      for left, _right, _ in rows)
        for mask in range(1, 1 << width):
          predicted = tuple((value & mask).bit_count() & 1 for value in coded)
          candidates.append((
            _errors(actual, predicted),
            f"log(root={root},offset={offset}) parity-mask={mask:#x}",
          ))
    candidates.sort()
    print(
      f"p={prime} rows={len(rows)} best-input-parity-errors={best_parity[0]} "
      f"mask={best_parity[1]:#x}"
    )
    for errors, description in candidates[:5]:
      print(f"  errors={errors}: {description}")


if __name__ == "__main__":
  main()
