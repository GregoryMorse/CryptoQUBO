#!/usr/bin/env python3
"""Derive affine dyadic inverse leaves by Boolean quotient-space lifting.

Suppose an affine radix represents inversion modulo ``2**r``.  On lifting to
``2**(r+1)``, every old radix coefficient has only one new binary choice:
add ``2**r`` or do not.  After fixing representatives modulo ``2**r``, the
remaining error is therefore one Boolean column, considered modulo the GF(2)
span of the existing radix coordinates.

This script searches that quotient for a bounded number of direct quadratic
technology cells.  The cell library is deliberately small and compositional:
two-input AND of literals and three-input majority of literals.  Each accepted
cell has a fixed nonnegative quadratic graph penalty, so a uniformly bounded
number of cells per lift would give a linear-size bounded-coefficient QUBO
compiler (with ordinary copy routing used to control accumulated fields).

The search is exact and solver-free.  Every emitted modular identity is
verified exhaustively at every requested exponent.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import itertools
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import _majority_optimized_inverse_dag_spec


@dataclass(frozen=True)
class Signal:
  name: str
  column: int
  weight: int
  kind: str
  inputs: tuple[int, ...] = ()
  phases: tuple[int, ...] = ()


def _column(values) -> int:
  result = 0
  for index, value in enumerate(values):
    result |= int(bool(value)) << index
  return result


def _values(column: int, rows: int) -> tuple[int, ...]:
  return tuple((column >> row) & 1 for row in range(rows))


def _majority(values: tuple[int, int, int]) -> int:
  return int(sum(values) >= 2)


class BinarySpan:
  """Column-space elimination with exact representation recovery."""

  def __init__(self, columns: tuple[int, ...]):
    self.columns = columns
    self.basis: dict[int, tuple[int, int]] = {}
    for index, vector in enumerate(columns):
      self._insert(vector, 1 << index)

  def _insert(self, vector: int, provenance: int) -> None:
    while vector:
      pivot = vector.bit_length() - 1
      entry = self.basis.get(pivot)
      if entry is None:
        self.basis[pivot] = (vector, provenance)
        return
      vector ^= entry[0]
      provenance ^= entry[1]

  def reduce(self, vector: int) -> tuple[int, int]:
    provenance = 0
    # A quotient vector can have leading rows outside the span.  They must
    # remain in the canonical remainder while lower available pivots are
    # still eliminated; stopping at the first missing leading pivot would
    # make equivalent cosets appear different.
    for pivot in sorted(self.basis, reverse=True):
      if vector & (1 << pivot):
        entry = self.basis[pivot]
        vector ^= entry[0]
        provenance ^= entry[1]
    return vector, provenance


def _base(exponent: int = 7) -> tuple[int, int, list[Signal]]:
  if exponent != 7:
    raise ValueError("the audited base is exponent seven")
  width = exponent - 1
  rows = 1 << width
  directions = tuple(1 << bit for bit in range(1, exponent))
  singleton, monomials, majorities = _majority_optimized_inverse_dag_spec(
    exponent, directions,
  )
  if monomials:
    raise AssertionError("the exponent-seven base ceased to be majority-only")
  signals = []
  for bit, weight in enumerate(singleton):
    signals.append(Signal(
      f"x{bit}", _column((word >> bit) & 1 for word in range(rows)),
      int(weight), "input",
    ))
  for number, (bits, weight) in enumerate(majorities):
    signals.append(Signal(
      f"m{number}_{'_'.join(map(str, bits))}",
      _column(
        _majority(tuple((word >> bit) & 1 for bit in bits))
        for word in range(rows)
      ),
      int(weight), "majority", tuple(bits), (0, 0, 0),
    ))
  offset = 1
  verify(exponent, offset, signals)
  return exponent, offset, signals


def verify(exponent: int, offset: int, signals: list[Signal]) -> None:
  modulus = 1 << exponent
  width = exponent - 1
  rows = 1 << width
  for word in range(rows):
    represented = offset + sum(
      signal.weight * ((signal.column >> word) & 1)
      for signal in signals
    )
    target = pow(1 + 2 * word, -1, modulus)
    if represented % modulus != target:
      raise AssertionError(
        f"dyadic lift failed at r={exponent}, word={word}: "
        f"{represented % modulus} != {target}"
      )


def _extend_columns(signals: list[Signal], old_rows: int) -> list[Signal]:
  return [
    Signal(
      signal.name, signal.column | (signal.column << old_rows),
      signal.weight, signal.kind, signal.inputs, signal.phases,
    )
    for signal in signals
  ]


def _gate_candidates(signals: list[Signal], rows: int) -> list[Signal]:
  """Generate distinct direct AND/majority columns over existing signals."""
  mask = (1 << rows) - 1
  candidates: dict[int, Signal] = {}
  for first, second in itertools.combinations(range(len(signals)), 2):
    left = signals[first].column
    right = signals[second].column
    for phases in itertools.product((0, 1), repeat=2):
      a = left ^ (mask if phases[0] else 0)
      b = right ^ (mask if phases[1] else 0)
      column = a & b
      candidates.setdefault(column, Signal(
        f"and({signals[first].name}^{phases[0]},"
        f"{signals[second].name}^{phases[1]})",
        column, 0, "and", (first, second), phases,
      ))
  for chosen in itertools.combinations(range(len(signals)), 3):
    raw = tuple(signals[index].column for index in chosen)
    for phases in itertools.product((0, 1), repeat=3):
      a, b, c = tuple(
        column ^ (mask if phase else 0)
        for column, phase in zip(raw, phases)
      )
      column = (a & b) | (a & c) | (b & c)
      candidates.setdefault(column, Signal(
        "maj(" + ",".join(
          f"{signals[index].name}^{phase}"
          for index, phase in zip(chosen, phases)
        ) + ")",
        column, 0, "majority", chosen, phases,
      ))
  return list(candidates.values())


def _select_coset_cells(
    target: int,
    span: BinarySpan,
    candidates: list[Signal],
    maximum_cells: int,
) -> tuple[list[Signal], int]:
  target_remainder, _ = span.reduce(target)
  if target_remainder == 0:
    return [], 0

  # Quotient-equivalent gates differ only by coefficient lifts of existing
  # coordinates.  Keep the simplest representative of each nonzero coset.
  representatives: dict[int, Signal] = {}
  for candidate in candidates:
    remainder, _ = span.reduce(candidate.column)
    if remainder:
      incumbent = representatives.get(remainder)
      score = (len(candidate.inputs), candidate.name)
      if incumbent is None or score < (len(incumbent.inputs), incumbent.name):
        representatives[remainder] = candidate
  if maximum_cells >= 1 and target_remainder in representatives:
    return [representatives[target_remainder]], target_remainder

  items = list(representatives.items())
  if maximum_cells >= 2:
    for remainder, candidate in items:
      other = target_remainder ^ remainder
      if other in representatives and other != remainder:
        return [candidate, representatives[other]], target_remainder

  if maximum_cells >= 3:
    pair: dict[int, tuple[Signal, Signal]] = {}
    for first in range(len(items)):
      r1, c1 = items[first]
      for second in range(first + 1, len(items)):
        r2, c2 = items[second]
        pair.setdefault(r1 ^ r2, (c1, c2))
    for remainder, candidate in items:
      wanted = target_remainder ^ remainder
      if wanted in pair and candidate not in pair[wanted]:
        return [candidate, *pair[wanted]], target_remainder
  if maximum_cells >= 4:
    pair: dict[int, tuple[Signal, Signal]] = {}
    for first in range(len(items)):
      r1, c1 = items[first]
      for second in range(first + 1, len(items)):
        r2, c2 = items[second]
        pair.setdefault(r1 ^ r2, (c1, c2))
    for residue, first_pair in pair.items():
      other_pair = pair.get(target_remainder ^ residue)
      if other_pair is None:
        continue
      selected = (*first_pair, *other_pair)
      if len(set(selected)) == 4:
        return list(selected), target_remainder
  raise ValueError(
    f"carry coset needs more than {maximum_cells} direct cells; "
    f"quotient candidates={len(representatives)}"
  )


def _preferred_recurrence_cells(
    new_exponent: int,
    signals: list[Signal],
    rows: int,
    candidates: list[Signal],
) -> list[Signal]:
  """Return the observed shifted majority template when it is available."""
  if new_exponent < 11:
    return []
  by_name = {signal.name: signal.column for signal in signals}
  try:
    raw = [by_name[f"x{index}"] for index in range(new_exponent - 1)]
  except KeyError:
    return []
  mask = (1 << rows) - 1

  def majority(first: int, second: int, third: int) -> int:
    return (first & second) | (first & third) | (second & third)

  base = majority(raw[0], raw[1], raw[2])
  a = majority(raw[0], raw[1], raw[new_exponent - 5])
  b = majority(raw[0], raw[2], raw[new_exponent - 6])
  c = majority(raw[0], raw[3], raw[new_exponent - 7])
  earlier_a = majority(raw[0], raw[1], raw[new_exponent - 8])
  d = majority(raw[0], base ^ mask, earlier_a ^ mask)
  columns = [a, d, b, c]
  if new_exponent >= 13:
    earlier_c = majority(raw[0], raw[3], raw[new_exponent - 9])
    columns.extend((
      majority(raw[0], raw[1], earlier_c),
      majority(raw[0], raw[4], raw[new_exponent - 8]),
    ))
  if new_exponent >= 14:
    earlier_c = majority(raw[0], raw[3], raw[new_exponent - 10])
    columns.append(majority(raw[0], raw[2], earlier_c))
  by_column = {candidate.column: candidate for candidate in candidates}
  if any(column not in by_column for column in columns):
    return []
  return [by_column[column] for column in columns]


def lift(
    exponent: int,
    offset: int,
    old_signals: list[Signal],
    maximum_cells: int,
) -> tuple[int, int, list[Signal], dict]:
  old_rows = 1 << (exponent - 1)
  new_exponent = exponent + 1
  rows = old_rows * 2
  modulus = 1 << new_exponent
  lift_bit = 1 << exponent
  signals = _extend_columns(old_signals, old_rows)
  high = Signal(
    f"x{exponent - 1}", ((1 << old_rows) - 1) << old_rows,
    0, "input",
  )
  signals.append(high)

  delta_values = []
  for word in range(rows):
    represented = offset + sum(
      signal.weight * ((signal.column >> word) & 1)
      for signal in signals
    )
    target = pow(1 + 2 * word, -1, modulus)
    difference = (target - represented) % modulus
    if difference not in (0, lift_bit):
      raise AssertionError("old radix did not lift modulo its source modulus")
    delta_values.append(difference // lift_bit)
  delta = _column(delta_values)

  constant = (1 << rows) - 1
  span = BinarySpan((constant, *(signal.column for signal in signals)))
  candidates = _gate_candidates(signals, rows)
  target_remainder, _ = span.reduce(delta)
  preferred = _preferred_recurrence_cells(
    new_exponent, signals, rows, candidates,
  )
  preferred_remainder = target_remainder
  for candidate in preferred:
    preferred_remainder ^= span.reduce(candidate.column)[0]
  if preferred and not preferred_remainder \
      and len(preferred) <= maximum_cells:
    selected = preferred
  else:
    selected, target_remainder = _select_coset_cells(
      delta, span, candidates, maximum_cells,
    )
  residual = delta
  for candidate in selected:
    residual ^= candidate.column
  remainder, provenance = span.reduce(residual)
  if remainder:
    raise AssertionError("selected cells did not close the carry coset")

  if provenance & 1:
    offset += lift_bit
  updated = []
  for index, signal in enumerate(signals):
    weight = signal.weight + (
      lift_bit if provenance & (1 << (index + 1)) else 0
    )
    updated.append(Signal(
      signal.name, signal.column, weight % modulus, signal.kind,
      signal.inputs, signal.phases,
    ))
  for candidate in selected:
    updated.append(Signal(
      candidate.name, candidate.column, lift_bit, candidate.kind,
      candidate.inputs, candidate.phases,
    ))
  offset %= modulus
  verify(new_exponent, offset, updated)
  record = {
    "source_exponent": exponent,
    "exponent": new_exponent,
    "modulus": modulus,
    "new_cells": len(selected),
    "selected_cells": [
      {
        "name": cell.name,
        "kind": cell.kind,
        "inputs": list(cell.inputs),
        "phases": list(cell.phases),
      }
      for cell in selected
    ],
    "signals": len(updated),
    "radix_variables": 2 * (new_exponent - 1) + (
      len(updated) - (new_exponent - 1)
    ),
    "carry_coset_bits": target_remainder.bit_count(),
    "candidate_cells": len(candidates),
  }
  return new_exponent, offset, updated, record


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--maximum-exponent", type=int, default=14)
  parser.add_argument("--maximum-cells-per-lift", type=int, default=3)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 7 <= args.maximum_exponent <= 18:
    parser.error("require 7 <= maximum exponent <= 18")
  if not 0 <= args.maximum_cells_per_lift <= 7:
    parser.error("require 0 <= maximum cells per lift <= 7")

  exponent, offset, signals = _base()
  records = []
  status = "sat"
  message = "verified through requested exponent"
  while exponent < args.maximum_exponent:
    try:
      exponent, offset, signals, record = lift(
        exponent, offset, signals, args.maximum_cells_per_lift,
      )
      records.append(record)
      print(json.dumps(record), flush=True)
    except ValueError as error:
      status = "not_found"
      message = str(error)
      break
  payload = {
    "format": "cryptoqubo.dyadic-quadratic-gate-lift.v1",
    "status": status,
    "message": message,
    "base_exponent": 7,
    "maximum_requested_exponent": args.maximum_exponent,
    "maximum_cells_per_lift": args.maximum_cells_per_lift,
    "reached_exponent": exponent,
    "offset": offset,
    "signals": [
      {
        "name": signal.name,
        "weight": signal.weight,
        "kind": signal.kind,
        "inputs": list(signal.inputs),
        "phases": list(signal.phases),
      }
      for signal in signals
    ],
    "records": records,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "status": status,
    "reached_exponent": exponent,
    "signals": len(signals),
    "message": message,
  }))


if __name__ == "__main__":
  main()
