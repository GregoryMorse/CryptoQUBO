"""Exact small-rank optimization of XOR-equation QUBO quotients.

An even-parity equation on a Boolean support ``S`` may be written, for any
pivot ``p in S``, as

``sum(S - {p}) - p - 2*q = 0``.

The integer quotient ``q`` is nonnegative on every satisfying row.  Its
binary bits are auxiliary Boolean functions.  A system of XOR equations may
first be changed by any invertible GF(2) row operation, and quotient bits that
have identical truth columns may share one physical variable.

This module exhaustively chooses the row basis and pivots for small systems.
It is the exact counterpart of the heuristic ``simplify_xor_system`` pass
used by the original compiler.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations, product
from typing import Hashable, Mapping, Sequence

__all__ = [
  "OptimizedXorEquation",
  "XorBasisOptimization",
  "optimize_xor_equation_basis",
]


@dataclass(frozen=True)
class OptimizedXorEquation:
  source_mask: int
  support: tuple[Hashable, ...]
  pivot: Hashable
  quotient_truth_columns: tuple[tuple[int, ...], ...]


@dataclass(frozen=True)
class XorBasisOptimization:
  rank: int
  equations: tuple[OptimizedXorEquation, ...]
  new_quotient_truth_columns: tuple[tuple[int, ...], ...]
  reused_quotient_truth_columns: tuple[tuple[int, ...], ...]
  bases_checked: int
  pivot_assignments_checked: int

  @property
  def new_auxiliary_count(self) -> int:
    return len(self.new_quotient_truth_columns)


def _gf2_rank(values: Sequence[int]) -> int:
  basis: dict[int, int] = {}
  rank = 0
  for original in values:
    value = int(original)
    while value:
      pivot = value.bit_length() - 1
      if pivot in basis:
        value ^= basis[pivot]
      else:
        basis[pivot] = value
        rank += 1
        break
  return rank


def _column_up_to_complement(
    column: Sequence[int | bool],
) -> tuple[int, ...]:
  direct = tuple(map(int, column))
  complement = tuple(1 - value for value in direct)
  return min(direct, complement)


def optimize_xor_equation_basis(
    equation_supports: Sequence[Sequence[Hashable]],
    satisfying_assignments: Sequence[Mapping[Hashable, int | bool]],
    *,
    reusable_truth_columns: Sequence[Sequence[int | bool]] = (),
    maximum_rank: int = 6,
) -> XorBasisOptimization:
  """Minimize distinct binary quotient columns over every GF(2) row basis."""

  supports = tuple(frozenset(support) for support in equation_supports)
  rank = len(supports)
  if rank == 0:
    return XorBasisOptimization(0, (), (), (), 1, 1)
  if rank > maximum_rank:
    raise ValueError(
      f"exact XOR-basis enumeration is limited to rank {maximum_rank}"
    )
  if _gf2_rank(tuple(1 << index for index in range(rank))) != rank:
    raise AssertionError("the source equation coordinate system is malformed")
  assignments = tuple(satisfying_assignments)
  reusable = {
    _column_up_to_complement(column)
    for column in reusable_truth_columns
  }
  if any(len(column) != len(assignments) for column in reusable):
    raise ValueError("a reusable truth column has the wrong length")

  variants: dict[
    int,
    tuple[
      tuple[
        Hashable,
        frozenset[Hashable],
        tuple[tuple[int, ...], ...],
        frozenset[tuple[int, ...]],
        frozenset[tuple[int, ...]],
      ],
      ...,
    ],
  ] = {}
  for mask in range(1, 1 << rank):
    support: set[Hashable] = set()
    for index, source in enumerate(supports):
      if (mask >> index) & 1:
        support.symmetric_difference_update(source)
    if not support:
      raise ValueError("the supplied XOR equations are linearly dependent")
    choices = []
    for pivot in sorted(
        support, key=lambda value: (type(value).__name__, repr(value))
    ):
      quotients = []
      for assignment in assignments:
        difference = (
          sum(int(assignment[value]) for value in support if value != pivot)
          - int(assignment[pivot])
        )
        if difference < 0 or difference & 1:
          raise ValueError(
            "a supplied assignment does not satisfy every XOR equation"
          )
        quotients.append(difference // 2)
      width = max(quotients, default=0).bit_length()
      columns = tuple(
        tuple((quotient >> position) & 1 for quotient in quotients)
        for position in range(width)
      )
      canonical = tuple(map(_column_up_to_complement, columns))
      choices.append((
        pivot,
        frozenset(support),
        columns,
        frozenset(
          column for column in canonical if column not in reusable
        ),
        frozenset(
          column for column in canonical if column in reusable
        ),
      ))
    variants[mask] = tuple(choices)

  best = None
  bases_checked = 0
  pivot_assignments_checked = 0
  bases = tuple(
    basis
    for basis in combinations(range(1, 1 << rank), rank)
    if _gf2_rank(basis) == rank
  )
  # A cheap incumbent makes branch-and-bound effective immediately.
  source_basis = tuple(1 << index for index in range(rank))
  bases = tuple(sorted(
    bases,
    key=lambda basis: (
      basis != source_basis,
      sum(len(variants[mask]) for mask in basis),
      basis,
    ),
  ))
  for basis in bases:
    bases_checked += 1
    choices_so_far = []

    def visit(
        position: int,
        new_columns: frozenset[tuple[int, ...]],
        reused_columns: frozenset[tuple[int, ...]],
        total_columns: int,
        total_support: int,
    ) -> None:
      nonlocal best, pivot_assignments_checked
      if best is not None:
        lower_score = (
          len(new_columns), total_columns, total_support
        )
        if lower_score >= best[0]:
          return
      if position == rank:
        pivot_assignments_checked += 1
        score = (
          len(new_columns), total_columns, total_support
        )
        if best is None or score < best[0]:
          best = (
            score,
            basis,
            tuple(choices_so_far),
            tuple(sorted(new_columns)),
            tuple(sorted(reused_columns)),
          )
        return
      for choice in variants[basis[position]]:
        choices_so_far.append(choice)
        visit(
          position + 1,
          new_columns | choice[3],
          reused_columns | choice[4],
          total_columns + len(choice[2]),
          total_support + len(choice[1]),
        )
        choices_so_far.pop()

    visit(0, frozenset(), frozenset(), 0, 0)
  if best is None:
    raise AssertionError("no GF(2) equation basis was enumerated")
  _score, basis, choices, new_columns, reused_columns = best
  equations = tuple(
    OptimizedXorEquation(
      mask,
      tuple(sorted(
        choice[1], key=lambda value: (type(value).__name__, repr(value))
      )),
      choice[0],
      choice[2],
    )
    for mask, choice in zip(basis, choices)
  )
  return XorBasisOptimization(
    rank,
    equations,
    new_columns,
    reused_columns,
    bases_checked,
    pivot_assignments_checked,
  )
