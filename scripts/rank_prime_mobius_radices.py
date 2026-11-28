#!/usr/bin/env python3
"""Rank every bounded affine radix by exact inverse Möbius sparsity.

For an odd prime ``p`` and a gap-free basis ``d`` summing to ``p - 2``,

    x -> 1 + sum(d[i] * x[i])

covers every nonzero residue.  Its modular inverse has a unique multilinear
polynomial on the Boolean cube.  This script enumerates the complete bounded
radix family and ranks it by the number of nonzero Möbius coefficients.

The count is an immediate lower bound on the variables used by the direct
Möbius construction: every nonzero coefficient needs a right-radix bit.
The additional ``closure`` count is the minimum number of zero-coefficient
intermediate monomials needed to build that support through binary AND gates.
It is computed exactly by dynamic programming over all downward closures.
"""

from __future__ import annotations

import argparse
import heapq
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import gap_free_subset_sum_bases


def inverse_mobius_support(
    modulus: int,
    directions: tuple[int, ...],
) -> tuple[int, ...]:
  """Return masks with nonzero coefficients in the inverse polynomial."""
  width = len(directions)
  values = [
    pow(
      1 + sum(
        directions[bit]
        for bit in range(width) if mask & (1 << bit)
      ),
      -1,
      modulus,
    )
    for mask in range(1 << width)
  ]
  for bit in range(width):
    coordinate = 1 << bit
    for mask in range(1 << width):
      if mask & coordinate:
        values[mask] = (
          values[mask] - values[mask ^ coordinate]
        ) % modulus
  return tuple(mask for mask, coefficient in enumerate(values) if coefficient)


def minimum_and_closure(
    width: int,
    support: tuple[int, ...],
) -> tuple[int, tuple[int, ...]]:
  """Return the exact minimum extra masks needed by chained binary ANDs.

  A degree-at-least-two monomial can be built when at least one immediate
  predecessor is already available.  Constant and singleton masks are free.
  For the widths used here (at most eight in the intended campaign), dynamic
  programming over the required masks is tiny compared with radix enumeration.
  """
  required = frozenset(mask for mask in support if mask.bit_count() >= 2)
  available = frozenset((0, *(1 << bit for bit in range(width))))
  if not required:
    return 0, ()
  constructible = set(available)
  pending = set(required)
  while True:
    ready = {
      mask for mask in pending
      if any(
        mask ^ (1 << bit) in constructible
        for bit in range(width) if mask & (1 << bit)
      )
    }
    if not ready:
      break
    constructible.update(ready)
    pending.difference_update(ready)
  if not pending:
    return 0, ()

  # Work upward.  A state is the subset of required monomials already built;
  # optional intermediate masks are retained in the second component.  For a
  # fixed required subset, keep only inclusion-minimal optional closures.
  states: dict[frozenset[int], set[frozenset[int]]] = {
    frozenset(): {frozenset()}
  }
  while states:
    completed = states.get(required)
    if completed:
      best = min(completed, key=lambda item: (len(item), tuple(sorted(item))))
      return len(best), tuple(sorted(best))
    next_states: dict[frozenset[int], set[frozenset[int]]] = {}
    for built_required, optional_sets in states.items():
      for optional in optional_sets:
        built = available | built_required | optional
        candidates = set()
        for mask in required - built_required:
          if any(
              mask ^ (1 << bit) in built
              for bit in range(width) if mask & (1 << bit)
          ):
            candidates.add(mask)
        # Optional masks matter only when they are an immediate predecessor
        # of a still-required mask.
        for target in required - built_required:
          for bit in range(width):
            if not target & (1 << bit):
              continue
            parent = target ^ (1 << bit)
            if parent.bit_count() >= 2 and parent not in built:
              if any(
                  parent ^ (1 << parent_bit) in built
                  for parent_bit in range(width)
                  if parent & (1 << parent_bit)
              ):
                candidates.add(parent)
        for mask in candidates:
          if mask in required:
            new_required = built_required | {mask}
            new_optional = optional
          else:
            new_required = built_required
            new_optional = optional | {mask}
          bucket = next_states.setdefault(new_required, set())
          if any(existing <= new_optional for existing in bucket):
            continue
          bucket.difference_update(
            existing for existing in bucket if new_optional < existing
          )
          bucket.add(new_optional)
    states = next_states
  raise AssertionError("every Boolean monomial has a singleton-rooted path")


def rank_prime_mobius_radices(
    modulus: int,
    *,
    width: int | None = None,
    limit: int = 20,
    include_masks: bool = False,
) -> dict[str, object]:
  """Exhaustively rank the bounded affine family for one odd prime."""
  if modulus < 3 or any(
      modulus % divisor == 0
      for divisor in range(2, math.isqrt(modulus) + 1)
  ):
    raise ValueError("modulus must be an odd prime")
  if width is None:
    width = math.ceil(math.log2(modulus - 1))
  if width < 1 or (1 << width) < modulus - 1:
    raise ValueError("width is too small to cover every nonzero residue")
  if limit < 1:
    raise ValueError("limit must be positive")

  retained: list[
    tuple[tuple[int, int, int, tuple[int, ...]], dict[str, object]]
  ] = []
  tested = 0
  support_histogram: dict[int, int] = {}
  for directions in gap_free_subset_sum_bases(modulus - 2, width):
    tested += 1
    support = inverse_mobius_support(modulus, directions)
    support_size = len(support)
    support_histogram[support_size] = support_histogram.get(support_size, 0) + 1
    # Closure optimization cannot improve a candidate whose support count
    # already loses to every retained result.
    worst_support = (
      -retained[0][0][0] if len(retained) == limit else None
    )
    if worst_support is not None and support_size > worst_support:
      continue
    extra_count, extras = minimum_and_closure(width, support)
    total_variables = 1 + width + support_size + extra_count
    objective = (
      -support_size,
      -extra_count,
      -total_variables,
      tuple(-weight for weight in directions),
    )
    row = {
      "directions": list(directions),
      "support_count": support_size,
      "and_intermediate_count": extra_count,
      "direct_total_variables": total_variables,
    }
    if include_masks:
      row["support"] = list(support)
      row["and_intermediates"] = list(extras)
    item = (objective, row)
    if len(retained) < limit:
      heapq.heappush(retained, item)
    elif objective > retained[0][0]:
      heapq.heapreplace(retained, item)

  ranked = [
    row for _objective, row in sorted(retained, reverse=True)
  ]
  return {
    "modulus": modulus,
    "width": width,
    "bases_tested": tested,
    "minimum_support_count": ranked[0]["support_count"],
    "minimum_direct_total_variables": min(
      int(row["direct_total_variables"]) for row in ranked
    ),
    "support_histogram": {
      str(count): support_histogram[count]
      for count in sorted(support_histogram)
    },
    "radices": ranked,
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("moduli", type=int, nargs="+")
  parser.add_argument("--width", type=int)
  parser.add_argument("--limit", type=int, default=20)
  parser.add_argument("--include-masks", action="store_true")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  results = [
    rank_prime_mobius_radices(
      modulus,
      width=args.width,
      limit=args.limit,
      include_masks=args.include_masks,
    )
    for modulus in args.moduli
  ]
  serialized = json.dumps({"results": results}, indent=2) + "\n"
  if args.output is None:
    print(serialized, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(serialized, encoding="utf-8")


if __name__ == "__main__":
  main()
