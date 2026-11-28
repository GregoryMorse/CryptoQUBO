#!/usr/bin/env python3
"""Scan primes for the p=31 inverse-permutation signed-circuit template.

The template keeps six valid ``x`` rows fixed and permutes their inverse
``y`` values by two disjoint directed 3-cycles.  Two cycles are paired when
their changes to every visible ``x_i*y_j`` moment cancel.  A small exact
backtracking problem then asks whether arbitrary lower-row quotient bits can
also match all linear, ``x*q``, ``y*q``, and ``q*q`` moments.  A successful
pair is therefore a complete balanced unit-weight degree-two Farkas circuit,
not merely a heuristic resemblance to the modulus-31 example.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from hashlib import sha256
import itertools
import json
from pathlib import Path


def _is_prime(value: int) -> bool:
  if value < 2:
    return False
  if value % 2 == 0:
    return value == 2
  divisor = 3
  while divisor * divisor <= value:
    if value % divisor == 0:
      return False
    divisor += 2
  return True


def _bounded_weights(maximum: int) -> tuple[int, ...]:
  if maximum <= 0:
    return ()
  width = maximum.bit_length()
  prefix = tuple(1 << bit for bit in range(width - 1))
  return prefix + (maximum - sum(prefix),)


def _encode(value: int, weights: tuple[int, ...]) -> tuple[int, ...]:
  prefix = sum(weights[:-1])
  final = int(value > prefix)
  remainder = value - final * weights[-1]
  bits = tuple((remainder >> bit) & 1
               for bit in range(len(weights) - 1)) + (final,)
  if sum(bit * weight for bit, weight in zip(bits, weights)) != value:
    raise AssertionError("bounded quotient encoding failed")
  return bits


def _bits(value: int, width: int) -> tuple[int, ...]:
  return tuple((value >> bit) & 1 for bit in range(width))


def _cycle_delta(
  indices: tuple[int, int, int],
  x_bits: tuple[tuple[int, ...], ...],
  y_bits: tuple[tuple[int, ...], ...],
) -> bytes:
  """Encode the signed change to all x-by-y moments in one directed cycle."""
  width = len(x_bits[0])
  delta = [0] * (width * width)
  for source, target in zip(indices, indices[1:] + indices[:1]):
    for x_bit in range(width):
      if not x_bits[source][x_bit]:
        continue
      offset = x_bit * width
      for y_bit in range(width):
        delta[offset + y_bit] += (
          y_bits[target][y_bit] - y_bits[source][y_bit]
        )
  # A three-cycle moment difference lies in [-3, 3].
  return bytes(value + 3 for value in delta)


def _negate_delta(delta: bytes) -> bytes:
  return bytes(6 - value for value in delta)


def _quotient_masks(
  chosen: tuple[int, ...],
  targets: tuple[int, ...],
  x_bits: tuple[tuple[int, ...], ...],
  y_bits: tuple[tuple[int, ...], ...],
  q_bits: tuple[tuple[int, ...], ...],
) -> tuple[int, ...] | None:
  """Recover six lower quotient words matching every remaining moment."""
  count = len(chosen)
  width = len(x_bits[0])
  quotient_width = len(q_bits[0])
  upper_x = tuple(x_bits[index] for index in chosen)
  upper_y = tuple(y_bits[index] for index in chosen)
  lower_y = tuple(y_bits[index] for index in targets)
  upper_q = tuple(q_bits[index] for index in chosen)
  possible: list[tuple[int, ...]] = []
  for quotient_bit in range(quotient_width):
    wanted = (
      sum(row[quotient_bit] for row in upper_q),
      *(sum(upper_x[row][bit] * upper_q[row][quotient_bit]
             for row in range(count)) for bit in range(width)),
      *(sum(upper_y[row][bit] * upper_q[row][quotient_bit]
             for row in range(count)) for bit in range(width)),
    )
    candidates = []
    for mask in range(1 << count):
      actual = (
        mask.bit_count(),
        *(sum(upper_x[row][bit] * ((mask >> row) & 1)
               for row in range(count)) for bit in range(width)),
        *(sum(lower_y[row][bit] * ((mask >> row) & 1)
               for row in range(count)) for bit in range(width)),
      )
      if actual == wanted:
        candidates.append(mask)
    if not candidates:
      return None
    possible.append(tuple(candidates))

  wanted_pairs = {
    (first, second): sum(
      row[first] * row[second] for row in upper_q
    )
    for first in range(quotient_width)
    for second in range(first + 1, quotient_width)
  }
  order = tuple(sorted(range(quotient_width), key=lambda bit: len(possible[bit])))
  selected: dict[int, int] = {}

  def visit(position: int) -> bool:
    if position == len(order):
      return True
    bit = order[position]
    for mask in possible[bit]:
      if all(
        (mask & other_mask).bit_count()
        == wanted_pairs[min(bit, other_bit), max(bit, other_bit)]
        for other_bit, other_mask in selected.items()
      ):
        selected[bit] = mask
        if visit(position + 1):
          return True
        del selected[bit]
    return False

  if not visit(0):
    return None
  return tuple(selected[bit] for bit in range(quotient_width))


def _forbidden_colorings(
  upper: tuple[tuple[int, ...], ...],
  lower: tuple[tuple[int, ...], ...],
) -> tuple[int, ...]:
  def moment(rows: tuple[tuple[int, ...], ...], mask: int) -> tuple[int, ...]:
    return (mask.bit_count(),) + tuple(
      sum(row[column] for index, row in enumerate(rows) if (mask >> index) & 1)
      for column in range(len(rows[0]))
    )

  lower_moments = {
    moment(lower, mask) for mask in range(1 << len(lower))
  }
  return tuple(
    mask for mask in range(1 << len(upper))
    if moment(upper, mask) in lower_moments
  )


def _quadratic_moments(rows: tuple[tuple[int, ...], ...]) -> tuple[int, ...]:
  width = len(rows[0])
  return (
    len(rows),
    *(sum(row[index] for row in rows) for index in range(width)),
    *(sum(row[first] * row[second] for row in rows)
      for first in range(width) for second in range(first + 1, width)),
  )


def _permute_mask(mask: int, permutation: tuple[int, ...]) -> int:
  return sum(((mask >> old) & 1) << new
             for new, old in enumerate(permutation))


def _canonical_predicate(forbidden: tuple[int, ...], arity: int) -> tuple[int, ...]:
  """Canonicalize a Boolean forbidden set under permutations of its rows."""
  return min(
    tuple(sorted(_permute_mask(mask, permutation) for mask in forbidden))
    for permutation in itertools.permutations(range(arity))
  )


def find_three_cycle_circuit(prime: int) -> dict | None:
  """Return the first exact two-three-cycle circuit for ``prime`` if present."""
  if not _is_prime(prime) or prime == 2:
    raise ValueError("the modulus must be an odd prime")
  width = (prime - 1).bit_length()
  quotient_weights = _bounded_weights(prime - 2)
  xs = tuple(range(1, prime))
  ys = tuple(pow(value, -1, prime) for value in xs)
  qs = tuple((x * y - 1) // prime for x, y in zip(xs, ys))
  x_bits = tuple(_bits(value, width) for value in xs)
  y_bits = tuple(_bits(value, width) for value in ys)
  q_bits = tuple(_encode(value, quotient_weights) for value in qs)
  by_delta: dict[bytes, list[tuple[int, int, int]]] = defaultdict(list)
  cycles = 0
  xy_pairs = 0
  for triple in itertools.combinations(range(len(xs)), 3):
    for cycle in (triple, (triple[0], triple[2], triple[1])):
      cycles += 1
      delta = _cycle_delta(cycle, x_bits, y_bits)
      for other in by_delta.get(_negate_delta(delta), ()):
        if set(cycle) & set(other):
          continue
        xy_pairs += 1
        chosen = other + cycle
        target_by_source = {
          source: target
          for directed in (other, cycle)
          for source, target in zip(directed, directed[1:] + directed[:1])
        }
        targets = tuple(target_by_source[source] for source in chosen)
        masks = _quotient_masks(
          chosen, targets, x_bits, y_bits, q_bits
        )
        if masks is None:
          continue
        lower_q_bits = tuple(
          tuple((mask >> row) & 1 for mask in masks)
          for row in range(6)
        )
        upper_rows = tuple(
          x_bits[index] + y_bits[index] + q_bits[index] for index in chosen
        )
        lower_rows = tuple(
          x_bits[source] + y_bits[target] + lower_q
          for source, target, lower_q in zip(chosen, targets, lower_q_bits)
        )
        if _quadratic_moments(upper_rows) != _quadratic_moments(lower_rows):
          raise AssertionError("candidate failed complete degree-two moments")
        if any(xs[source] * ys[target] % prime == 1
               for source, target in zip(chosen, targets)):
          raise AssertionError("candidate lower row satisfies the relation")
        forbidden = _forbidden_colorings(upper_rows, lower_rows)
        canonical = _canonical_predicate(forbidden, 6)
        return {
          "modulus": prime,
          "residue_bits": width,
          "quotient_weights": quotient_weights,
          "cycles_enumerated": cycles,
          "xy_pairs_checked": xy_pairs,
          "cycles": tuple(
            tuple(xs[index] for index in directed)
            for directed in (other, cycle)
          ),
          "upper_rows": tuple(
            {
              "x": xs[index], "y": ys[index], "q": qs[index],
              "q_bits": q_bits[index],
            }
            for index in chosen
          ),
          "lower_rows": tuple(
            {
              "x": xs[source], "y": ys[target],
              "q": sum(bit * weight for bit, weight in zip(
                lower_q, quotient_weights
              )),
              "q_bits": lower_q,
            }
            for source, target, lower_q in zip(chosen, targets, lower_q_bits)
          ),
          "forbidden_colorings": forbidden,
          "forbidden_count": len(forbidden),
          "allowed_count": (1 << 6) - len(forbidden),
          "zero_moments_verified": True,
          "all_lower_rows_invalid": True,
          "predicate_canonical": canonical,
          "predicate_sha256": sha256(
            bytes(canonical)
          ).hexdigest(),
        }
      by_delta[delta].append(cycle)
  return None


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("primes", type=int, nargs="*")
  parser.add_argument("--prime-range", type=int, nargs=2, metavar=("LOW", "HIGH"))
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  primes = list(args.primes)
  if args.prime_range is not None:
    low, high = args.prime_range
    primes.extend(value for value in range(low, high + 1) if _is_prime(value))
  primes = list(dict.fromkeys(primes))
  if not primes:
    parser.error("provide primes or --prime-range")
  records = []
  for prime in primes:
    result = find_three_cycle_circuit(prime)
    if result is None:
      record = {"modulus": prime, "found": False}
      print(f"p={prime}: no exact two-three-cycle circuit")
    else:
      record = {"found": True, **result}
      print(
        f"p={prime}: exact circuit cycles={result['cycles']} "
        f"forbidden={result['forbidden_count']}/64 "
        f"predicate={result['predicate_sha256'][:16]}"
      )
    records.append(record)
  payload = {
    "format": "cryptoqubo.inverse-three-cycle-scan.v1",
    "records": records,
  }
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
  main()
