"""Variable-fixing restriction order and bound propagation for multipliers."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

__all__ = [
  "MultiplicationBoundEvidence",
  "MultiplicationRestrictionBound",
  "is_multiplication_restriction",
  "propagate_multiplication_restriction_bounds",
]


def _shape(shape: tuple[int, int]) -> tuple[int, int]:
  first, second = map(int, shape)
  if first < 1 or second < 1:
    raise ValueError("multiplication widths must be positive")
  return tuple(sorted((first, second)))


def is_multiplication_restriction(
  smaller: tuple[int, int], larger: tuple[int, int]
) -> bool:
  """Whether one unsigned multiplication graph is a fixing restriction.

  Operand exchange is allowed.  After ordering widths, high operand bits are
  fixed to zero and the now-impossible high product bits are also fixed to
  zero.  The remaining semantic relation is exactly the smaller graph.
  """

  small = _shape(smaller)
  large = _shape(larger)
  return small[0] <= large[0] and small[1] <= large[1]


@dataclass(frozen=True)
class MultiplicationBoundEvidence:
  shape: tuple[int, int]
  auxiliaries: int
  certificate: str

  def __post_init__(self) -> None:
    object.__setattr__(self, "shape", _shape(self.shape))
    if self.auxiliaries < 0:
      raise ValueError("an auxiliary bound cannot be negative")


@dataclass(frozen=True)
class MultiplicationRestrictionBound:
  shape: tuple[int, int]
  lower: int | None
  upper: int | None
  lower_source: MultiplicationBoundEvidence | None
  upper_source: MultiplicationBoundEvidence | None


def propagate_multiplication_restriction_bounds(
  shapes: Iterable[tuple[int, int]],
  *,
  lower_bounds: Iterable[MultiplicationBoundEvidence] = (),
  upper_bounds: Iterable[MultiplicationBoundEvidence] = (),
) -> tuple[MultiplicationRestrictionBound, ...]:
  """Propagate lower bounds upward and upper bounds downward in the DAG."""

  targets = tuple(dict.fromkeys(_shape(shape) for shape in shapes))
  lowers = tuple(lower_bounds)
  uppers = tuple(upper_bounds)
  result = []
  for target in targets:
    lower_candidates = tuple(
      evidence for evidence in lowers
      if is_multiplication_restriction(evidence.shape, target)
    )
    upper_candidates = tuple(
      evidence for evidence in uppers
      if is_multiplication_restriction(target, evidence.shape)
    )
    lower_source = max(
      lower_candidates,
      key=lambda evidence: evidence.auxiliaries,
      default=None,
    )
    upper_source = min(
      upper_candidates,
      key=lambda evidence: evidence.auxiliaries,
      default=None,
    )
    lower = None if lower_source is None else lower_source.auxiliaries
    upper = None if upper_source is None else upper_source.auxiliaries
    if lower is not None and upper is not None and lower > upper:
      raise ValueError(
        f"inconsistent propagated bounds for {target}: {lower}>{upper}"
      )
    result.append(MultiplicationRestrictionBound(
      target, lower, upper, lower_source, upper_source
    ))
  return tuple(result)
