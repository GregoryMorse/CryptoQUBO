"""Information-width measurements for diagonal multiplication windows.

This module deliberately measures *information* rather than QUBO exposure.
For a full interior multiplication column the arithmetic transition is

``carry + population = output + 2 * next_carry``.

With ``m`` partial products in every column, every legal boundary carry is in
``0..m-1``.  These states are pairwise continuation-distinguishable: setting
all future partial products to zero emits the binary expansion of the carry.
Consequently the reduced arithmetic MDD has exactly ``m`` states, or
``ceil(log2(m))`` binary state coordinates, at every interior boundary.

This is not an auxiliary upper bound.  Comparing it with ``q(m, B)`` measures
the exposure overhead that a composable QUBO tile pays beyond the information
which actually has to cross its boundaries.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from itertools import product

__all__ = [
  "InteriorCarryMddMeasurement",
  "interior_carry_mdd_measurement",
  "interior_carry_transition",
]


def _minimum_binary_width(count: int) -> int:
  if count < 1:
    raise ValueError("count must be positive")
  return (count - 1).bit_length()


def interior_carry_transition(
  term_count: int,
  carry: int,
  population: int,
) -> tuple[int, int]:
  """Return ``(output, next_carry)`` for one full interior column."""

  if term_count < 1:
    raise ValueError("term_count must be positive")
  if not 0 <= carry < term_count:
    raise ValueError("carry is outside the legal interior state domain")
  if not 0 <= population <= term_count:
    raise ValueError("population is outside 0..term_count")
  total = carry + population
  return total & 1, total >> 1


def _zero_continuation_signature(term_count: int, carry: int) -> tuple[int, ...]:
  """A distinguishing suffix for an arithmetic carry state."""

  width = _minimum_binary_width(term_count)
  emitted = []
  state = carry
  for _ in range(width):
    output, state = interior_carry_transition(term_count, state, 0)
    emitted.append(output)
  return tuple(emitted) + (state,)


@dataclass(frozen=True)
class InteriorCarryMddMeasurement:
  """Exact reduced-state statistics for a ``B``-column interior block."""

  term_count: int
  column_count: int
  boundary_state_count: int
  boundary_state_bits: int
  boundary_states: tuple[tuple[int, ...], ...]
  zero_continuation_signatures: tuple[tuple[int, ...], ...]
  abstract_block_transition_count: int
  multiplication_product_terms: int
  valid_semantic_rows: int
  internal_information_bits: int
  separate_column_exposure_upper_bound: int
  product_balance_exposure_upper_bound: int
  best_constructive_exposure_upper_bound: int
  exposure_upper_bound_per_column: float

  def as_dict(self) -> dict[str, object]:
    return asdict(self)


def interior_carry_mdd_measurement(
  term_count: int,
  column_count: int,
) -> InteriorCarryMddMeasurement:
  """Measure the exact carry MDD and current constructive exposure bounds.

  The abstract transition alphabet is the column population ``0..m``.  The
  count therefore describes the arithmetic carry automaton, not the number of
  factor assignments realizing each population word.  ``valid_semantic_rows``
  counts actual factor/carry assignments for the standard interior window
  layout with factor widths ``m`` and ``m+B-1``; outputs are functional.
  """

  if term_count < 1 or column_count < 1:
    raise ValueError("term_count and column_count must be positive")
  states = tuple(range(term_count))
  boundary_sets = [set(states)]
  current = set(states)
  for _ in range(column_count):
    current = {
      interior_carry_transition(term_count, carry, population)[1]
      for carry in current
      for population in range(term_count + 1)
    }
    if current != set(states):
      raise AssertionError("the claimed interior carry domain is not closed")
    boundary_sets.append(current)
  signatures = tuple(
    _zero_continuation_signature(term_count, carry) for carry in states
  )
  if len(set(signatures)) != len(states):
    raise AssertionError("zero continuation failed to distinguish carry states")

  # Count the deterministic abstract block edges explicitly.  Keeping this
  # as an enumeration makes the measurement self-checking at research sizes.
  block_edges = set()
  for carry_in in states:
    for populations in product(range(term_count + 1), repeat=column_count):
      carry = carry_in
      output = 0
      for column, population in enumerate(populations):
        bit, carry = interior_carry_transition(term_count, carry, population)
        output |= bit << column
      block_edges.add((carry_in, populations, output, carry))

  state_bits = _minimum_binary_width(term_count)
  separate = column_count * (term_count - 1)
  separate += (column_count - 1) * state_bits
  global_balance = term_count * column_count - 1
  best = min(separate, global_balance)
  # m factor bits, m+B-1 opposite factor bits, and m legal carries.  The B
  # output bits and outgoing carry are uniquely determined.
  valid_rows = (1 << (2 * term_count + column_count - 1)) * term_count
  return InteriorCarryMddMeasurement(
    term_count=term_count,
    column_count=column_count,
    boundary_state_count=term_count,
    boundary_state_bits=state_bits,
    boundary_states=tuple(tuple(sorted(values)) for values in boundary_sets),
    zero_continuation_signatures=signatures,
    abstract_block_transition_count=len(block_edges),
    multiplication_product_terms=term_count * column_count,
    valid_semantic_rows=valid_rows,
    internal_information_bits=(column_count - 1) * state_bits,
    separate_column_exposure_upper_bound=separate,
    product_balance_exposure_upper_bound=global_balance,
    best_constructive_exposure_upper_bound=best,
    exposure_upper_bound_per_column=best / column_count,
  )
