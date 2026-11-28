#!/usr/bin/env python3
"""Greedily cover 3-by-4 multiplication obstructions with cheap circuit bits.

The inner problem is coefficient-free set cover, not QUBO synthesis.  Its
library contains serial/block carries, carry thresholds, partial products,
and ordinary small Boolean circuit signals.  An optional final exposure tests
only the selected tiny codebook.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.multiplication_qubo import (
  make_rectangular_multiplication_relation,
  serial_multiplication_carry_values,
)
from compiler.scalable_exposure_qubo import (
  synthesize_fixed_multiplication_witness_qubo,
)
from compiler.trade_circuit_cover import (
  CircuitSignalCandidate,
  enumerate_trade_circuit_covers,
  generate_small_circuit_columns,
)


FIRST_BITS = 3
SECOND_BITS = 4
OPERAND_BITS = FIRST_BITS + SECOND_BITS
OPERAND_ROWS = 1 << OPERAND_BITS
OPERAND_MASK = (1 << OPERAND_ROWS) - 1


def _operands(row: int) -> tuple[int, int]:
  return row & 0b111, row >> FIRST_BITS


def _semantic_to_operand_row(semantic_row: int) -> int:
  left = semantic_row >> 11 & 0b111
  right = semantic_row >> 7 & 0b1111
  return left | right << FIRST_BITS


def _candidate(
  name: str,
  kind: str,
  cost: int,
  function,
) -> CircuitSignalCandidate | None:
  raw = sum(
    int(bool(function(*_operands(row)))) << row
    for row in range(OPERAND_ROWS)
  )
  complement = OPERAND_MASK ^ raw
  column, inverted = (
    (raw, False) if raw <= complement else (complement, True)
  )
  if column in (0, OPERAND_MASK):
    return None
  return CircuitSignalCandidate(
    kind, (), column, inverted, cost,
    f"not({name})" if inverted else name,
  )


def _library() -> tuple[CircuitSignalCandidate, ...]:
  candidates = list(generate_small_circuit_columns(
    OPERAND_BITS,
    include_cubes=False,
    symmetric_scopes=(
      tuple(range(FIRST_BITS)),
      tuple(range(FIRST_BITS, OPERAND_BITS)),
      tuple(range(OPERAND_BITS)),
    ),
  ))
  carries = tuple(
    _candidate(
      f"serial_carry_bit_{index}",
      "serial-carry",
      1 + index // 3,
      lambda left, right, index=index: (
        serial_multiplication_carry_values(
          FIRST_BITS, SECOND_BITS, left, right
        )[index]
      ),
    )
    for index in range(8)
  )
  candidates.extend(candidate for candidate in carries if candidate)
  for split in range(1, SECOND_BITS):
    maximum = 0
    values = {}
    for left in range(1 << FIRST_BITS):
      for right in range(1 << SECOND_BITS):
        carry = left * (right & ((1 << split) - 1)) >> split
        values[left, right] = carry
        maximum = max(maximum, carry)
    for bit in range(maximum.bit_length()):
      candidate = _candidate(
        f"block_carry_{split}.b{bit}",
        "block-carry",
        split,
        lambda left, right, bit=bit, values=values: (
          values[left, right] >> bit & 1
        ),
      )
      if candidate:
        candidates.append(candidate)
    for threshold in range(1, maximum + 1):
      candidate = _candidate(
        f"block_carry_{split}>={threshold}",
        "carry-threshold",
        split + 1,
        lambda left, right, threshold=threshold, values=values: (
          values[left, right] >= threshold
        ),
      )
      if candidate:
        candidates.append(candidate)
  for first in range(FIRST_BITS):
    for second in range(SECOND_BITS):
      candidate = _candidate(
        f"a{first}*b{second}",
        "partial-product",
        1,
        lambda left, right, first=first, second=second: (
          (left >> first & 1) & (right >> second & 1)
        ),
      )
      if candidate:
        candidates.append(candidate)
  best = {}
  for candidate in candidates:
    previous = best.get(candidate.column)
    if previous is None or (
      candidate.rewrite_cost,
      candidate.kind,
      candidate.expression,
    ) < (
      previous.rewrite_cost,
      previous.kind,
      previous.expression,
    ):
      best[candidate.column] = candidate
  return tuple(best.values())


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--covers", type=int, default=8)
  parser.add_argument("--expose", action="store_true")
  parser.add_argument("--time-limit", type=float, default=120)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  relation = make_rectangular_multiplication_relation(
    FIRST_BITS, SECOND_BITS
  )
  library = _library()
  covers = enumerate_trade_circuit_covers(
    relation,
    14,
    OPERAND_BITS,
    _semantic_to_operand_row,
    limit=args.covers,
    candidates=library,
  )
  records = []
  for cover in covers:
    selected = tuple(cover.selected)
    exposure = None
    if args.expose:
      functions = tuple(
        lambda left, right, column=candidate.column: (
          column >> (left | right << FIRST_BITS) & 1
        )
        for candidate in selected
      )
      exposure = asdict(synthesize_fixed_multiplication_witness_qubo(
        FIRST_BITS,
        SECOND_BITS,
        functions,
        time_limit=args.time_limit,
        separator_time_limit=min(20, args.time_limit),
      ))
    records.append({
      "selected_count": len(selected),
      "selected": [
        {
          **asdict(candidate),
          "column": hex(candidate.column),
        }
        for candidate in selected
      ],
      "trade_hits": cover.selected_hit_counts,
      "exposure": exposure,
    })
  payload = {
    "format": "cryptoqubo.mul3x4-greedy-carry-cover",
    "relation": "unsigned-3-by-4-multiplication",
    "coefficient_search_in_cover": False,
    "candidate_count": len(library),
    "trade_count": len(covers[0].hyperedges) if covers else 0,
    "covers": records,
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
    print(args.output)


if __name__ == "__main__":
  main()
