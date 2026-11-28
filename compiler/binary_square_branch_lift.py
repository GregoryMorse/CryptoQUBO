"""Structured branch lifts of compact ordinary-square auxiliary codebooks.

A width-``w`` square codebook assigns a short label to every ``w``-bit input.
When a new most-significant input bit is introduced, the usual periodic lift
copies the same label into both halves.  That unnecessarily freezes the state
names on the new high-bit branch.

For a two-bit codebook there are only four states and hence only 24 possible
renamings.  This module enumerates those branch-local renamings exactly.  The
construction adds no auxiliary variables: it is a larger, structured search
neighbourhood around the known compact codebook.
"""

from __future__ import annotations

from itertools import permutations
from typing import Sequence

from sat_qubo.binary_square import KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS

__all__ = [
  "branch_permuted_square_supports",
  "square_codebook_labels",
  "two_bit_branch_permutations",
]


def square_codebook_labels(
    width: int,
    supports: Sequence[Sequence[int]] | None = None,
) -> tuple[int, ...]:
  """Return the integer auxiliary label assigned to every valid input."""

  if width < 1:
    raise ValueError("width must be positive")
  if supports is None:
    try:
      supports = KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS[width]
    except KeyError as error:
      raise ValueError(f"no known square codebook at width {width}") from error
  support_sets = tuple(frozenset(map(int, support)) for support in supports)
  if not support_sets:
    return (0,) * (1 << width)
  if any(
      value < 0 or value >= 1 << width
      for support in support_sets for value in support
  ):
    raise ValueError("a support value lies outside the source width")
  return tuple(
    sum(
      int(value in support) << (len(support_sets) - 1 - coordinate)
      for coordinate, support in enumerate(support_sets)
    )
    for value in range(1 << width)
  )


def branch_permuted_square_supports(
    source_width: int,
    permutation: Sequence[int],
    supports: Sequence[Sequence[int]] | None = None,
) -> tuple[tuple[int, ...], ...]:
  """Lift a codebook one bit and rename states on the high-bit branch.

  The low branch retains the source labels exactly.  If ``u`` is the low
  ``source_width``-bit word, the high branch receives
  ``permutation[label[u]]``.  State bits remain most-significant first, as in
  :func:`sat_qubo.binary_square.binary_square_auxiliary_columns`.
  """

  labels = square_codebook_labels(source_width, supports)
  auxiliary_count = (
    len(supports)
    if supports is not None
    else len(KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS[source_width])
  )
  state_count = 1 << auxiliary_count
  permutation = tuple(map(int, permutation))
  if tuple(sorted(permutation)) != tuple(range(state_count)):
    raise ValueError("permutation must contain every codebook state once")

  target_size = 1 << (source_width + 1)
  high_bit = 1 << source_width
  lifted_labels = []
  for value in range(target_size):
    source_label = labels[value & (high_bit - 1)]
    lifted_labels.append(
      source_label if value < high_bit else permutation[source_label]
    )
  return tuple(
    tuple(
      value for value, label in enumerate(lifted_labels)
      if label >> (auxiliary_count - 1 - coordinate) & 1
    )
    for coordinate in range(auxiliary_count)
  )


def two_bit_branch_permutations() -> tuple[tuple[int, ...], ...]:
  """Return all 24 state renamings for a two-coordinate codebook."""

  return tuple(permutations(range(4)))
