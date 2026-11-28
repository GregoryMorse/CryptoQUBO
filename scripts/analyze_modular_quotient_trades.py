#!/usr/bin/env python3
"""Measure residual quadratic trades after exposing modular quotients."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.trade_qubo import (
  octahedral_trade_hyperedges,
  one_bit_trade_inconsistency_core,
)


def _bounded_weights(maximum: int) -> tuple[int, ...]:
  if maximum <= 0:
    return ()
  width = maximum.bit_length()
  prefix = tuple(1 << bit for bit in range(width - 1))
  return prefix + (maximum - sum(prefix),)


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


def _encode(value: int, weights: tuple[int, ...]) -> tuple[int, ...]:
  if not weights:
    return ()
  prefix = sum(weights[:-1])
  final = int(value > prefix)
  remainder = value - final * weights[-1]
  result = tuple((remainder >> bit) & 1
                 for bit in range(len(weights) - 1)) + (final,)
  if sum(bit * weight for bit, weight in zip(result, weights)) != value:
    raise AssertionError("bounded quotient encoding failed")
  return result


def _gf2_rank(edges: tuple[tuple[int, ...], ...]) -> int:
  rows = sorted({row for edge in edges for row in edge})
  positions = {row: index for index, row in enumerate(rows)}
  pivots: dict[int, int] = {}
  for edge in edges:
    mask = sum(1 << positions[row] for row in edge)
    while mask:
      pivot = mask.bit_length() - 1
      if pivot not in pivots:
        pivots[pivot] = mask
        break
      mask ^= pivots[pivot]
  return len(pivots)


def _minimum_state_width(
  edges: tuple[tuple[int, ...], ...], maximum_width: int,
) -> tuple[int | None, str]:
  if not edges:
    return 0, "no residual trades"
  if one_bit_trade_inconsistency_core(edges) is None:
    return 1, "one-bit Gaussian system is consistent"
  for width in range(2, maximum_width + 1):
    coloring = _state_coloring(edges, width)
    if coloring is not None:
      return width, f"{width}-bit residual syndrome SAT"
  return None, f"UNSAT through {maximum_width} state bits"


def _state_coloring(
  edges: tuple[tuple[int, ...], ...], width: int, phase_seed: int | None = None,
) -> dict[int, int] | None:
  """Return one exact nonzero-syndrome coloring of every trade."""

  try:
    from pysat.solvers import Solver
  except ImportError:
    return None
  semantic_rows = tuple(sorted({row for edge in edges for row in edge}))
  if not semantic_rows:
    return {}
  width = int(width)
  if width < 1:
    raise ValueError("state width must be positive")
  variables = {
    (row, coordinate): 1 + index * width + coordinate
    for index, row in enumerate(semantic_rows)
    for coordinate in range(width)
  }
  next_variable = 1 + len(variables)
  solver = Solver(name="cadical195")

  def xor2(output: int, first: int, second: int) -> None:
    solver.add_clause((-first, -second, -output))
    solver.add_clause((first, second, -output))
    solver.add_clause((first, -second, output))
    solver.add_clause((-first, second, output))

  try:
    for coordinate in range(width):
      solver.add_clause((-variables[semantic_rows[0], coordinate],))
    for edge in edges:
      syndromes = []
      for coordinate in range(width):
        first_xor, second_xor, syndrome = range(
          next_variable, next_variable + 3
        )
        next_variable += 3
        xor2(first_xor, variables[edge[0], coordinate],
             variables[edge[1], coordinate])
        xor2(second_xor, first_xor, variables[edge[2], coordinate])
        xor2(syndrome, second_xor, variables[edge[3], coordinate])
        syndromes.append(syndrome)
      solver.add_clause(syndromes)
    if phase_seed is not None:
      import random

      rng = random.Random(int(phase_seed))
      solver.set_phases([
        variable if rng.getrandbits(1) else -variable
        for variable in variables.values()
      ])
    if not solver.solve():
      return None
    positive = {literal for literal in solver.get_model() if literal > 0}
    return {
      row: sum(
        (variables[row, coordinate] in positive)
        << (width - 1 - coordinate)
        for coordinate in range(width)
      )
      for row in semantic_rows
    }
  finally:
    solver.delete()

def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("primes", type=int, nargs="*")
  parser.add_argument(
    "--prime-range", type=int, nargs=2, metavar=("LOW", "HIGH"),
    help="also analyze every prime in the inclusive interval",
  )
  parser.add_argument("--maximum-state-bits", type=int, default=4)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  selected_primes = list(args.primes)
  if args.prime_range is not None:
    low, high = args.prime_range
    selected_primes.extend(
      value for value in range(low, high + 1) if _is_prime(value)
    )
  selected_primes = list(dict.fromkeys(selected_primes))
  if not selected_primes:
    parser.error("provide primes or --prime-range")
  records = []
  for prime in selected_primes:
    if not _is_prime(prime):
      parser.error(f"{prime} is not prime")
    width = (prime - 1).bit_length()
    input_count = 2 * width
    rows = tuple(itertools.product((0, 1), repeat=input_count))

    def values(row: tuple[int, ...]) -> tuple[int, int]:
      return (
        sum(bit << index for index, bit in enumerate(row[:width])),
        sum(bit << index for index, bit in enumerate(row[width:])),
      )

    predicate = tuple(
      left < prime and right < prime and left * right % prime == 1
      for row in rows for left, right in (values(row),)
    )
    care = tuple(
      left < prime and right < prime
      for row in rows for left, right in (values(row),)
    )
    trades = octahedral_trade_hyperedges(
      predicate, input_count, care_mask=care
    )
    quotient_weights = _bounded_weights(max(0, prime - 2))
    quotient_by_row = {}
    for row_index, row in enumerate(rows):
      if not predicate[row_index]:
        continue
      left, right = values(row)
      quotient_by_row[row_index] = _encode(
        (left * right - 1) // prime, quotient_weights
      )
    residual = tuple(
      edge for edge in trades
      if all(
        sum(quotient_by_row[row][coordinate] for row in edge) % 2 == 0
        for coordinate in range(len(quotient_weights))
      )
    )
    core = one_bit_trade_inconsistency_core(residual)
    minimum_width, width_message = _minimum_state_width(
      residual, int(args.maximum_state_bits)
    )
    state_coloring = (
      _state_coloring(residual, minimum_width)
      if minimum_width is not None and minimum_width > 0 else {}
    )
    record = {
      "modulus": prime,
      "residue_bits": width,
      "quotient_bits": len(quotient_weights),
      "trades": len(trades),
      "residual_trades": len(residual),
      "residual_rank": _gf2_rank(residual),
      "one_state_trade_status": "unsat" if core else "sat",
      "one_state_inconsistency_core_trades": (
        0 if core is None else len(core.hyperedge_indices)
      ),
      "minimum_trade_state_bits": minimum_width,
      "minimum_trade_state_message": width_message,
      "state_witnesses": tuple(
        {
          "semantic_row": row_index,
          "x": values(rows[row_index])[0],
          "y": values(rows[row_index])[1],
          "state": int(state_coloring.get(row_index, 0)),
        }
        for row_index in sorted(quotient_by_row)
      ),
    }
    if core is not None:
      record["one_state_inconsistency_core"] = [
        [
          {
            "semantic_row": row_index,
            "x": values(rows[row_index])[0],
            "y": values(rows[row_index])[1],
            "quotient": (
              values(rows[row_index])[0] * values(rows[row_index])[1] - 1
            ) // prime,
          }
          for row_index in residual[edge_index]
        ]
        for edge_index in core.hyperedge_indices
      ]
    records.append(record)
    print(
      f"p={prime} bits={width} quotient_bits={len(quotient_weights)} "
      f"trades={len(trades)} residual={len(residual)} "
      f"residual_rank={record['residual_rank']} "
      f"one_state_trade_status={'unsat' if core else 'sat'} "
      f"core_trades={0 if core is None else len(core.hyperedge_indices)} "
      f"minimum_trade_state={minimum_width} ({width_message})"
    )
  if args.output is not None:
    payload = {
      "format": "cryptoqubo.modular-quotient-trade-ladder.v1",
      "records": records,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
      json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
  main()
