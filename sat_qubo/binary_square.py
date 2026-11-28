"""Exact helpers for the unsigned binary relation ``x*x == y``.

The ordinary square relation is deliberately kept separate from modular
squaring.  Its doubled cross-products give the column recurrence

``carry[k] + diagonal[k] + cross_products[k]
    = y[k] + 2*carry[k + 1]``.

The small auxiliary supports below were recovered from the historical direct
QUBO experiments in :mod:`sat_qubo.qubo_encoding` and then independently
verified against the complete lifted Boolean cube.
"""

from __future__ import annotations

from dataclasses import dataclass

__all__ = [
  "HISTORICAL_BINARY_SQUARE_AUXILIARY_SUPPORTS",
  "KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS",
  "SCHOOLBOOK_CARRY_BINARY_SQUARE_AUXILIARY_SUPPORTS",
  "SquareColumn",
  "binary_square_auxiliary_columns",
  "binary_square_relation_table",
  "binary_square_semantic_bits",
  "square_column_trace",
]


HISTORICAL_BINARY_SQUARE_AUXILIARY_SUPPORTS = {
  4: ((5, 13),),
  5: (
    (1, 4, 6, 10, 14, 16, 19, 20, 22, 24, 25, 26, 30, 31),
    (4, 5, 6, 7, 10, 11, 12, 13, 14, 15,
     19, 20, 21, 22, 23, 24, 25, 26, 27),
  ),
}

# This nested codebook retains every source-width coordinate as a function of
# the low source bits.  Its first bit has the especially useful equivalent
# form ``a0 = x2*y3`` on every valid square.  The width-five refinement was
# found in 19 seconds and gives substantially smaller coefficients than the
# historical free codebook.
KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS = {
  4: ((5, 13),),
  5: (
    (5, 13, 21, 29),
    (1, 3, 4, 5, 8, 9, 12, 13, 14, 15, 16,
     17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27),
  ),
}

# Structurally transparent minimum-width alternatives recovered by exact
# schoolbook-collapse calibration.  At width four a single retained product
# suffices.  At width five the same product plus the nonzero late carry
# ``carry_in[7]`` is an exact two-auxiliary codebook.  These are intentionally
# kept beside, rather than replacing, the lower-coefficient known codebook.
SCHOOLBOOK_CARRY_BINARY_SQUARE_AUXILIARY_SUPPORTS = {
  4: (
    (6, 7, 14, 15),  # x1*x2
  ),
  5: (
    (6, 7, 14, 15, 22, 23, 30, 31),  # x1*x2
    (12, 13, 14, 15, 23, 26, 27, 28, 29, 30, 31),  # carry_in[7] >= 1
  ),
}


@dataclass(frozen=True)
class SquareColumn:
  """One least-significant-first column of a binary square."""

  index: int
  diagonal: int
  cross_products: int
  carry_in: int
  total: int
  output: int
  carry_out: int


def binary_square_semantic_bits(x: int, width: int) -> tuple[int, ...]:
  """Return MSB-first ``x`` and ``x*x`` bits used by compiler predicates."""

  if width < 1 or not 0 <= x < 1 << width:
    raise ValueError("x is outside the requested unsigned width")
  return tuple(
    (x >> shift) & 1 for shift in reversed(range(width))
  ) + tuple(
    (x * x >> shift) & 1 for shift in reversed(range(2 * width))
  )


def binary_square_relation_table(width: int) -> tuple[bool, ...]:
  """Return the MSB-first truth table for ``width`` input and ``2*width`` output bits."""

  if width < 1:
    raise ValueError("width must be positive")
  output_bits = 2 * width
  output_mask = (1 << output_bits) - 1
  return tuple(
    (index >> output_bits) ** 2 == (index & output_mask)
    for index in range(1 << (3 * width))
  )


def binary_square_auxiliary_columns(
  width: int,
  supports: tuple[tuple[int, ...], ...] | None = None,
) -> tuple[tuple[int, ...], ...]:
  """Expand supports on valid ``x`` values to full semantic truth columns."""

  if supports is None:
    try:
      supports = KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS[width]
    except KeyError as error:
      raise ValueError(f"no recovered supports for width {width}") from error
  support_sets = tuple(frozenset(support) for support in supports)
  table = binary_square_relation_table(width)
  output_bits = 2 * width
  return tuple(
    tuple(
      int(valid and (index >> output_bits) in support)
      for index, valid in enumerate(table)
    )
    for support in support_sets
  )


def square_column_trace(x: int, width: int) -> tuple[SquareColumn, ...]:
  """Evaluate the exact diagonal/cross-product carry recurrence for ``x*x``."""

  if width < 1 or not 0 <= x < 1 << width:
    raise ValueError("x is outside the requested unsigned width")
  carry = 0
  result = []
  for column in range(2 * width):
    diagonal = (
      (x >> (column // 2)) & 1
      if column % 2 == 0 and column // 2 < width
      else 0
    )
    cross_products = sum(
      ((x >> first) & 1) * ((x >> second) & 1)
      for first in range(width)
      for second in range(first + 1, width)
      if first + second + 1 == column
    )
    total = carry + diagonal + cross_products
    result.append(SquareColumn(
      column,
      diagonal,
      cross_products,
      carry,
      total,
      total & 1,
      total // 2,
    ))
    carry = total // 2
  if carry:
    raise AssertionError("a width-bit square overflowed its 2*width output")
  return tuple(result)
