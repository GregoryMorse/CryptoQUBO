#!/usr/bin/env python3
"""Audit whether the dyadic inverse state is a bounded-state transducer.

On the branch ``a0 XOR a1 = 1``, state bit ``s_j`` has the triangular form

    s_j = a_(j+2) XOR g_j(a0, a2, ..., a_(j+1)).

Large flattened ANFs do not rule out a carry-like recurrence.  A stronger
finite-width diagnostic is the number of inequivalent input prefixes: two
prefixes are equivalent when every continuation through a fixed horizon
produces the same remaining state bits.  A bounded-state low-to-high
transducer has a uniformly bounded number of these residual classes (two for
an ordinary carry chain).  Growth of the exact class count rules out that
specific bounded-state model in this coordinate order, although it does not
rule out a factored circuit with a different state or ordering.
"""

from __future__ import annotations

import argparse
import json
from functools import lru_cache
from pathlib import Path


@lru_cache(maxsize=None)
def singleton_coefficients(exponent: int) -> tuple[int, ...]:
  modulus = 1 << exponent
  return tuple(
    (pow(1 + (1 << (index + 1)), -1, modulus) - 1) % modulus
    for index in range(exponent - 1)
  )


def nonlinear_state(exponent: int, mask: int) -> int:
  modulus = 1 << exponent
  inverse = pow(1 + 2 * mask, -1, modulus)
  affine = 1 + sum(
    coefficient
    for index, coefficient in enumerate(singleton_coefficients(exponent))
    if mask & (1 << index)
  )
  remainder = (inverse - affine) % modulus
  if remainder % 64:
    raise AssertionError("nonlinear inverse remainder lost its factor 64")
  return remainder // 64


@lru_cache(maxsize=None)
def offset(branch: int, depth: int, prefix: int) -> int:
  """Return g_depth for a prefix of a2,...,a_(depth+1)."""
  exponent = depth + 7
  mask = branch | ((1 - branch) << 1) | (prefix << 2)
  return (nonlinear_state(exponent, mask) >> depth) & 1


def residual_profile(branch: int, horizon: int) -> dict[str, object]:
  # At the horizon there is no output left, so every full prefix is
  # equivalent.  Work backwards and canonically intern the two-transition
  # signatures at each depth.
  next_classes = [0] * (1 << horizon)
  rows: list[dict[str, int]] = [
    {
      "depth": horizon,
      "prefixes": 1 << horizon,
      "residual_classes": 1,
    }
  ]
  for depth in range(horizon - 1, -1, -1):
    signatures: dict[tuple[int, int, int, int], int] = {}
    current_classes: list[int] = []
    for prefix in range(1 << depth):
      g = offset(branch, depth, prefix)
      signature = (
        g,
        next_classes[prefix],
        1 - g,
        next_classes[prefix | (1 << depth)],
      )
      class_id = signatures.setdefault(signature, len(signatures))
      current_classes.append(class_id)
    rows.append(
      {
        "depth": depth,
        "prefixes": 1 << depth,
        "residual_classes": len(signatures),
      }
    )
    next_classes = current_classes
  rows.reverse()
  return {
    "branch_a0": branch,
    "horizon_state_bits": horizon,
    "maximum_residual_classes": max(
      row["residual_classes"] for row in rows
    ),
    "profile": rows,
  }


def suffix_memory_profile(maximum_state_bit: int) -> list[dict[str, object]]:
  """Find the shortest suffix of earlier state bits determining each g_j."""
  records = []
  for state_bit in range(maximum_state_bit + 1):
    width = state_bit + 1  # branch bit followed by prior state bits
    table: list[int | None] = [None] * (1 << width)
    exponent = state_bit + 7
    for branch in (0, 1):
      for high in range(1 << state_bit):
        mask = branch | ((1 - branch) << 1) | (high << 2)
        state = nonlinear_state(exponent, mask)
        state_prefix = state & ((1 << state_bit) - 1)
        index = branch | (state_prefix << 1)
        table[index] = (state >> state_bit) & 1
    if any(value is None for value in table):
      raise AssertionError("triangular state prefix was not bijective")

    minimum = None
    for suffix in range(state_bit + 1):
      seen: dict[int, int] = {}
      suffix_mask = (1 << suffix) - 1
      valid = True
      for index, raw_value in enumerate(table):
        branch = index & 1
        state_prefix = index >> 1
        key = branch | ((state_prefix & suffix_mask) << 1)
        value = int(raw_value)
        if key in seen and seen[key] != value:
          valid = False
          break
        seen[key] = value
      if valid:
        minimum = suffix
        break
    records.append(
      {
        "state_bit": state_bit,
        "prior_state_bits": state_bit,
        "minimum_suffix_state_bits_with_branch": minimum,
      }
    )
  return records


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--horizon", type=int, default=14)
  parser.add_argument("--maximum-state-bit", type=int, default=12)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  growth_horizons = list(range(8, args.horizon + 1, 2))
  result = {
    "interpretation": (
      "Exact finite-horizon residual classes for the natural low-to-high "
      "triangular transducer; unbounded growth refutes only a bounded-state "
      "recurrence in this state chart and ordering."
    ),
    "branches": [
      residual_profile(branch, args.horizon) for branch in (0, 1)
    ],
    "maximum_residual_class_growth": [
      {
        "horizon_state_bits": horizon,
        "branch_a0_0": residual_profile(0, horizon)[
          "maximum_residual_classes"
        ],
        "branch_a0_1": residual_profile(1, horizon)[
          "maximum_residual_classes"
        ],
      }
      for horizon in growth_horizons
    ],
    "state_coordinate_suffix_memory": suffix_memory_profile(
      args.maximum_state_bit
    ),
  }
  rendered = json.dumps(result, indent=2) + "\n"
  print(rendered, end="")
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()
