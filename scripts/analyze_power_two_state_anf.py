#!/usr/bin/env python3
"""Measure Boolean complexity hidden inside the triangular dyadic state map.

The all-width valuation theorem proves that, on ``a0 XOR a1 = 1``, state bit
``s_j`` has the triangular form ``a_(j+2) XOR g_j``.  Triangularity alone does
not make ``g_j`` affine or give a linear-size circuit.  This script computes
the exact ANF both in the original input prefix and after changing coordinates
from earlier input bits to the earlier state bits.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from analyze_power_two_mobius_state_width import nonlinear_state


def anf_masks(table: list[int]) -> tuple[int, ...]:
  coefficients = list(table)
  width = len(table).bit_length() - 1
  for bit in range(width):
    for mask in range(1 << width):
      if mask & (1 << bit):
        coefficients[mask] ^= coefficients[mask ^ (1 << bit)]
  return tuple(mask for mask, value in enumerate(coefficients) if value)


def anf_summary(table: list[int]) -> dict[str, object]:
  masks = anf_masks(table)
  return {
    "variables": len(table).bit_length() - 1,
    "terms": len(masks),
    "degree": max((mask.bit_count() for mask in masks), default=0),
    "terms_by_degree": {
      str(degree): sum(mask.bit_count() == degree for mask in masks)
      for degree in range(len(table).bit_length())
      if any(mask.bit_count() == degree for mask in masks)
    },
  }


def record(state_bit: int) -> dict[str, object]:
  exponent = state_bit + 7

  # Coordinates are b=a0 followed by a2,...,a_(j+2), with a1=1-b.
  direct_width = state_bit + 2
  direct_table: list[int] = []
  for word in range(1 << direct_width):
    low = word & 1
    mask = low | ((1 - low) << 1)
    for index in range(state_bit + 1):
      mask |= ((word >> (index + 1)) & 1) << (index + 2)
    direct_table.append(
      (nonlinear_state(exponent, mask) >> state_bit) & 1
    )

  # Set the newest input bit to zero.  Triangular bijectivity maps the
  # remaining a2,...,a_(j+1) uniquely to s0,...,s_(j-1).  Express the offset
  # g_j in variables b,s0,...,s_(j-1).
  recurrence_width = state_bit + 1
  recurrence_table: list[int | None] = [None] * (1 << recurrence_width)
  for low in (0, 1):
    for high in range(1 << state_bit):
      mask = low | ((1 - low) << 1) | (high << 2)
      state = nonlinear_state(exponent, mask)
      prefix = state & ((1 << state_bit) - 1)
      index = low | (prefix << 1)
      value = (state >> state_bit) & 1
      previous = recurrence_table[index]
      if previous is not None and previous != value:
        raise AssertionError("triangular state prefix was not bijective")
      recurrence_table[index] = value
  if any(value is None for value in recurrence_table):
    raise AssertionError("triangular state prefix missed a coordinate word")

  return {
    "state_bit": state_bit,
    "minimum_exponent": exponent,
    "direct_branch_anf": anf_summary(direct_table),
    "forward_offset_anf": anf_summary(
      [int(value) for value in recurrence_table]
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--maximum-state-bit", type=int, default=9)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  records = [record(bit) for bit in range(args.maximum_state_bit + 1)]
  rendered = json.dumps(records, indent=2) + "\n"
  print(rendered, end="")
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()
