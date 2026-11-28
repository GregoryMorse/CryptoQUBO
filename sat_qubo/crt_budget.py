"""Information-weighted auxiliary budgets for flat CRT constructions.

If a CRT cover contributes ``B`` bits and the global auxiliary allowance is

``scale * B * log2(B)``,

then a coprime modulus contributing ``log2(p)`` bits receives the fractional
share

``scale * log2(B) * log2(p)``.

This keeps local circuit searches honest about the global asymptotic target
without pretending that every modulus contributes an integral number of bits.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Sequence


__all__ = [
  "CrtAuxiliaryAllocation",
  "CrtAuxiliaryBudget",
  "allocate_crt_auxiliary_budget",
  "crt_modulus_auxiliary_allowance",
]


@dataclass(frozen=True)
class CrtAuxiliaryAllocation:
  modulus: int
  contributed_bits: float
  fractional_auxiliaries: float
  auxiliary_budget: int


@dataclass(frozen=True)
class CrtAuxiliaryBudget:
  target_bits: int
  scale: float
  global_budget: int
  exact_global_allowance: float
  covered_bits: float
  rounding_excess: int
  allocations: tuple[CrtAuxiliaryAllocation, ...]


def crt_modulus_auxiliary_allowance(
  modulus: int,
  target_bits: int,
  *,
  scale: float = 1.0,
) -> float:
  """Return one modulus's fractional share of ``scale*B*log2(B)``."""

  if modulus < 2:
    raise ValueError("modulus must be at least two")
  if target_bits < 2:
    raise ValueError("target_bits must be at least two")
  if not math.isfinite(scale) or scale < 0:
    raise ValueError("scale must be a finite nonnegative number")
  return scale * math.log2(target_bits) * math.log2(modulus)


def allocate_crt_auxiliary_budget(
  moduli: Sequence[int],
  target_bits: int,
  *,
  scale: float = 1.0,
  rounding: str = "ceil",
) -> CrtAuxiliaryBudget:
  """Allocate a global ``O(B log B)`` budget across coprime CRT moduli.

  ``rounding="ceil"`` independently rounds every local allowance upward.
  ``rounding="balanced"`` uses largest remainders so the integral allocations
  sum exactly to ``ceil(scale*log2(B)*sum(log2(p)))``.
  """

  values = tuple(map(int, moduli))
  if not values or any(value < 2 for value in values):
    raise ValueError("moduli must be a nonempty sequence of integers >= 2")
  if len(set(values)) != len(values):
    raise ValueError("duplicate moduli would double-count CRT coverage")
  for index, first in enumerate(values):
    for second in values[index + 1:]:
      if math.gcd(first, second) != 1:
        raise ValueError("information-weighted allocation requires coprime moduli")
  if rounding not in {"ceil", "balanced"}:
    raise ValueError("rounding must be 'ceil' or 'balanced'")

  contributions = tuple(math.log2(value) for value in values)
  fractions = tuple(
    crt_modulus_auxiliary_allowance(
      value, target_bits, scale=scale
    )
    for value in values
  )
  exact = sum(fractions)
  if rounding == "ceil":
    budgets = tuple(math.ceil(value) for value in fractions)
  else:
    floors = [math.floor(value) for value in fractions]
    remainder = math.ceil(exact) - sum(floors)
    order = sorted(
      range(len(values)),
      key=lambda index: (
        -(fractions[index] - floors[index]),
        -contributions[index],
        values[index],
      ),
    )
    for index in order[:remainder]:
      floors[index] += 1
    budgets = tuple(floors)

  global_budget = sum(budgets)
  return CrtAuxiliaryBudget(
    target_bits=target_bits,
    scale=scale,
    global_budget=global_budget,
    exact_global_allowance=exact,
    covered_bits=sum(contributions),
    rounding_excess=global_budget - math.ceil(exact),
    allocations=tuple(
      CrtAuxiliaryAllocation(modulus, bits, fraction, budget)
      for modulus, bits, fraction, budget
      in zip(values, contributions, fractions, budgets)
    ),
  )
