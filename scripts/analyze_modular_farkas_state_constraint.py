#!/usr/bin/env python3
"""Derive exact one-state coloring constraints from a signed Farkas circuit.

The base circuit already balances every degree-at-most-two moment in the
visible operand/quotient coordinates.  Adding one Boolean state coordinate
only introduces the moments ``s`` and ``s*z_i``.  An upper coloring is
therefore impossible precisely when some coloring of the lower circuit has
the same *weighted* selected degree-at-most-one visible moments.

Earlier versions handled only balanced unit-weight circuits.  The weighted
form below is equally exact and makes many more sparse dual rays useful.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def _bits(value: int, width: int) -> tuple[int, ...]:
  return tuple((value >> bit) & 1 for bit in range(width))


def derive_state_constraint(payload: dict, *, source: str = "") -> dict:
  """Project one exact base Farkas circuit onto its state colorings."""

  width = int(payload["residue_bits"])
  upper = tuple(row for row in payload["rows"] if row["kind"] == "upper")
  lower = tuple(row for row in payload["rows"] if row["kind"] == "lower")
  if not upper or not lower:
    raise ValueError("the signed circuit must have both upper and lower rows")
  if any(int(row["weight"]) <= 0 for row in upper):
    raise ValueError("upper circuit weights must be positive")
  if any(int(row["weight"]) >= 0 for row in lower):
    raise ValueError("lower circuit weights must be negative")

  def lifted(row) -> tuple[int, ...]:
    return _bits(int(row["x"]), width) + _bits(int(row["y"]), width) + tuple(
      map(int, row["q_bits"])
    )

  upper_bits = tuple(map(lifted, upper))
  lower_bits = tuple(map(lifted, lower))
  upper_weights = tuple(int(row["weight"]) for row in upper)
  lower_weights = tuple(-int(row["weight"]) for row in lower)

  def selected_moment(
      rows: tuple[tuple[int, ...], ...], weights: tuple[int, ...], mask: int,
  ) -> tuple[int, ...]:
    return (
      sum(weight for index, weight in enumerate(weights) if (mask >> index) & 1),
    ) + tuple(
      sum(
        weight * row[coordinate]
        for index, (row, weight) in enumerate(zip(rows, weights))
        if (mask >> index) & 1
      )
      for coordinate in range(len(rows[0]))
    )

  lower_moments = {}
  for mask in range(1 << len(lower_bits)):
    lower_moments.setdefault(
      selected_moment(lower_bits, lower_weights, mask), mask
    )
  forbidden = tuple(
    mask for mask in range(1 << len(upper_bits))
    if selected_moment(upper_bits, upper_weights, mask) in lower_moments
  )
  allowed = tuple(
    mask for mask in range(1 << len(upper_bits)) if mask not in forbidden
  )
  return {
    "format": "cryptoqubo.modular-farkas-state-constraint.v2",
    "source": source,
    "modulus": int(payload["modulus"]),
    "valid_pairs": tuple(
      (int(row["x"]), int(row["y"]), int(row["q"])) for row in upper
    ),
    "valid_weights": upper_weights,
    "invalid_pairs": tuple(
      (int(row["x"]), int(row["y"]), int(row["q"])) for row in lower
    ),
    "invalid_weights": lower_weights,
    "forbidden_colorings": forbidden,
    "forbidden_constraints": tuple(
      {
        "upper_mask": mask,
        "matching_lower_mask": lower_moments[
          selected_moment(upper_bits, upper_weights, mask)
        ],
      }
      for mask in forbidden
    ),
    "forbidden_count": len(forbidden),
    "allowed_colorings": allowed,
    "allowed_count": len(allowed),
    "complement_closed": all(
      ((1 << len(upper_bits)) - 1) ^ mask in forbidden for mask in forbidden
    ),
    # Every nonempty affine GF(2) solution set has power-of-two cardinality.
    # This is only a necessary diagnostic, not a claim of affine structure.
    "affine_cardinality_possible": (
      len(allowed) > 0 and len(allowed) & (len(allowed) - 1) == 0
    ),
    # Backward-compatible field name.  ``False`` is conclusive; ``True``
    # would still require closure tests before calling the set affine.
    "affine_solution_set": (
      len(allowed) > 0 and len(allowed) & (len(allowed) - 1) == 0
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificate", type=Path)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  payload = json.loads(args.certificate.read_text(encoding="utf-8"))
  upper = tuple(row for row in payload["rows"] if row["kind"] == "upper")
  lower = tuple(row for row in payload["rows"] if row["kind"] == "lower")
  if len(upper) > 24 or len(lower) > 24:
    raise ValueError(
      "state projection enumerates both circuit sides; use a sparse circuit"
    )
  result = derive_state_constraint(
    payload, source=args.certificate.as_posix()
  )
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
