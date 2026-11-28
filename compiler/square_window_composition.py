"""Composition and exact verification of square-window QUBO factors."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product
from typing import Mapping, Sequence

from .atom_qubo import evaluate_qubo, qubo_coefficient_count
from .global_exposure_qubo import FixedWitnessQubo
from .square_window_qubo import SquareWindowRelation

__all__ = [
  "ComposedSquareWindowQubo",
  "SquareWindowFactor",
  "compose_square_window_factors",
  "verify_square_window_composition",
]


@dataclass(frozen=True)
class SquareWindowFactor:
  """One verified ideal-QUBO window and its global variable bindings."""

  relation: SquareWindowRelation
  encoding: FixedWitnessQubo
  auxiliary_labels: tuple[str, ...]
  global_bindings: tuple[str, ...]

  def __post_init__(self) -> None:
    local_count = self.relation.input_count + len(self.auxiliary_labels)
    if self.encoding.status != "sat" or self.encoding.coefficients is None:
      raise ValueError("a factor needs a verified SAT encoding")
    if self.encoding.input_count != self.relation.input_count:
      raise ValueError("factor relation and encoding dimensions differ")
    if self.encoding.auxiliary_count != len(self.auxiliary_labels):
      raise ValueError("factor auxiliary labels have the wrong width")
    if len(self.global_bindings) != local_count:
      raise ValueError("factor needs one global binding per local variable")
    if len(set(self.global_bindings)) != len(self.global_bindings):
      raise ValueError("a factor cannot bind two local variables together")

  @property
  def local_variable_names(self) -> tuple[str, ...]:
    return self.relation.variable_names + self.auxiliary_labels


@dataclass(frozen=True)
class ComposedSquareWindowQubo:
  width: int
  variables: tuple[str, ...]
  semantic_variables: int
  auxiliary_variables: int
  coefficients: tuple[int, ...]
  factor_count: int

  @property
  def maximum_absolute_coefficient(self) -> int:
    return max(map(abs, self.coefficients), default=0)

  @property
  def nonzero_coefficients(self) -> int:
    return sum(value != 0 for value in self.coefficients)


def _coefficient_terms(
  coefficients: Sequence[int], names: Sequence[str]
):
  expected = qubo_coefficient_count(len(names))
  if len(coefficients) != expected:
    raise ValueError("local QUBO coefficient dimension is incorrect")
  yield (), int(coefficients[0])
  position = 1
  for name in names:
    yield (name,), int(coefficients[position])
    position += 1
  for first in range(len(names)):
    for second in range(first + 1, len(names)):
      yield (names[first], names[second]), int(coefficients[position])
      position += 1


def compose_square_window_factors(
  width: int,
  factors: Sequence[SquareWindowFactor],
) -> ComposedSquareWindowQubo:
  """Add nonnegative window penalties in a shared sparse variable space."""

  if width < 1 or not factors:
    raise ValueError("a positive width and at least one factor are required")
  semantic = (
    tuple(f"x{index}" for index in range(width))
    + tuple(f"y{index}" for index in range(2 * width))
  )
  auxiliary = tuple(dict.fromkeys(
    name
    for factor in factors
    for name in factor.global_bindings
    if name not in semantic
  ))
  variables = semantic + auxiliary
  position = {name: index for index, name in enumerate(variables)}
  terms: dict[tuple[int, ...], int] = {}
  for factor in factors:
    local_to_global = dict(zip(
      factor.local_variable_names, factor.global_bindings
    ))
    for local_names, coefficient in _coefficient_terms(
      factor.encoding.coefficients, factor.local_variable_names
    ):
      key = tuple(sorted(position[local_to_global[name]]
                         for name in local_names))
      terms[key] = terms.get(key, 0) + coefficient

  coefficients = [terms.get((), 0)]
  coefficients.extend(
    terms.get((index,), 0) for index in range(len(variables))
  )
  coefficients.extend(
    terms.get((first, second), 0)
    for first in range(len(variables))
    for second in range(first + 1, len(variables))
  )
  return ComposedSquareWindowQubo(
    width,
    variables,
    len(semantic),
    len(auxiliary),
    tuple(coefficients),
    len(factors),
  )


def _factor_minima(factor: SquareWindowFactor) -> tuple[int, ...]:
  original_count = factor.relation.input_count
  auxiliary_count = factor.encoding.auxiliary_count
  minima = []
  for original in product((0, 1), repeat=original_count):
    minima.append(min(
      int(evaluate_qubo(
        factor.encoding.coefficients, original + auxiliary
      ))
      for auxiliary in product((0, 1), repeat=auxiliary_count)
    ))
  return tuple(minima)


def verify_square_window_composition(
  width: int,
  factors: Sequence[SquareWindowFactor],
) -> tuple[bool, str]:
  """Exhaustively verify the projected square relation.

  Local witness bits are minimized independently inside each nonnegative
  factor.  Shared carry variables are enumerated globally.  This checks every
  ``(x, y)`` semantic row and every shared-carry assignment without enumerating
  the Cartesian product of all factor-local witnesses.
  """

  composed = compose_square_window_factors(width, factors)
  semantic = {
    *(f"x{index}" for index in range(width)),
    *(f"y{index}" for index in range(2 * width)),
  }
  shared = tuple(
    name for name in composed.variables[composed.semantic_variables:]
    if sum(name in factor.global_bindings for factor in factors) > 1
  )
  local_only = set(
    composed.variables[composed.semantic_variables:]
  ) - set(shared)
  expected_local = {
    name
    for factor in factors
    for name in factor.global_bindings[
      factor.relation.input_count:
    ]
  }
  if local_only != expected_local:
    return False, "a nonshared auxiliary is not a factor-local witness"

  minima = tuple(_factor_minima(factor) for factor in factors)
  for value in range(1 << width):
    fixed_x = {
      f"x{bit}": value >> bit & 1 for bit in range(width)
    }
    for output in range(1 << (2 * width)):
      fixed = {
        **fixed_x,
        **{
          f"y{bit}": output >> bit & 1 for bit in range(2 * width)
        },
      }
      best = None
      for shared_bits in product((0, 1), repeat=len(shared)):
        assignment = {**fixed, **dict(zip(shared, shared_bits))}
        energy = 0
        for factor, factor_minima in zip(factors, minima):
          row = 0
          for name in factor.global_bindings[:factor.relation.input_count]:
            row = (row << 1) | assignment[name]
          energy += factor_minima[row]
        best = energy if best is None else min(best, energy)
      expected = output == value * value
      if (best == 0) != expected:
        return (
          False,
          f"projected zero-set mismatch at x={value}, y={output}, "
          f"minimum={best}",
        )
      if best is None or best < 0:
        return False, "composition has a negative projected energy"
  return True, "exhaustive square-window composition verification passed"
