"""Solver-free technology mapping for relational arithmetic circuits.

The nodes in these circuits are exact nonnegative arithmetic relations rather
than directional Boolean gates.  A boundary carry is a physical internal wire
and a product witness is a tile-local auxiliary.  Enumerating column-window
boundaries is therefore a genuine circuit search with the lexicographic cost

``(total auxiliaries, maximum coefficient, quadratic terms)``.

No QUBO coefficient feasibility problem is solved during this search.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from typing import Callable, Iterable

from .arithmetic_relation_tiles import (
  ArithmeticRelationTile,
  windowed_unsigned_multiplication_tile,
  windowed_unsigned_square_tile,
)


__all__ = [
  "ArithmeticCircuitCandidate",
  "ArithmeticCircuitSynthesisResult",
  "synthesize_windowed_multiplication_circuit",
  "synthesize_windowed_square_circuit",
]


@dataclass(frozen=True)
class ArithmeticCircuitCandidate:
  boundaries: tuple[int, ...]
  tile: ArithmeticRelationTile

  @property
  def cost(self) -> tuple[int, int, int]:
    return (
      self.tile.local_auxiliaries,
      self.tile.maximum_absolute_coefficient,
      self.tile.quadratic_terms,
    )


@dataclass(frozen=True)
class ArithmeticCircuitSynthesisResult:
  relation: str
  widths: tuple[int, ...]
  explored_circuits: int
  best: ArithmeticCircuitCandidate
  pareto_frontier: tuple[ArithmeticCircuitCandidate, ...]


def _boundary_subsets(boundaries: Iterable[int]):
  values = tuple(boundaries)
  for count in range(len(values) + 1):
    yield from combinations(values, count)


def _dominates(
  first: ArithmeticCircuitCandidate,
  second: ArithmeticCircuitCandidate,
) -> bool:
  return (
    all(a <= b for a, b in zip(first.cost, second.cost))
    and first.cost != second.cost
  )


def _search(
  relation: str,
  widths: tuple[int, ...],
  eligible_boundaries: Iterable[int],
  build: Callable[[tuple[int, ...]], ArithmeticRelationTile],
) -> ArithmeticCircuitSynthesisResult:
  candidates = tuple(
    ArithmeticCircuitCandidate(boundaries, build(boundaries))
    for boundaries in _boundary_subsets(eligible_boundaries)
  )
  best = min(
    candidates,
    key=lambda candidate: (candidate.cost, candidate.boundaries),
  )
  frontier = tuple(sorted(
    (
      candidate for candidate in candidates
      if not any(
        _dominates(other, candidate) for other in candidates
      )
    ),
    key=lambda candidate: (candidate.cost, candidate.boundaries),
  ))
  return ArithmeticCircuitSynthesisResult(
    relation, widths, len(candidates), best, frontier
  )


def synthesize_windowed_multiplication_circuit(
  first_bits: int,
  second_bits: int,
) -> ArithmeticCircuitSynthesisResult:
  """Search every weighted column-window circuit for ``a*b=y``."""

  if first_bits < 2 or second_bits < 2:
    raise ValueError("windowed synthesis needs both widths >= 2")
  output_width = first_bits + second_bits
  return _search(
    "unsigned-multiplication",
    (first_bits, second_bits),
    range(2, output_width - 1),
    lambda boundaries: windowed_unsigned_multiplication_tile(
      first_bits, second_bits, boundaries
    ),
  )


def synthesize_windowed_square_circuit(
  width: int,
) -> ArithmeticCircuitSynthesisResult:
  """Search every weighted column-window circuit for ``x*x=y``."""

  if width < 2:
    raise ValueError("windowed synthesis needs width >= 2")
  return _search(
    "unsigned-square",
    (width,),
    range(3, 2 * width - 1),
    lambda boundaries: windowed_unsigned_square_tile(width, boundaries),
  )
