#!/usr/bin/env python3
"""Generate exact reusable multi-output zero-hidden-auxiliary cells."""

from __future__ import annotations

import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.zero_auxiliary_relation_qubo import (
  synthesize_zero_auxiliary_relation_qubo,
)
from compiler.mux_counter_qubo import (
  CELL_ID, compile_mux_counter_cell, mux_counter_output_words, cell_metadata,
)


OUTPUT = ROOT / "sat_qubo/data/qubo_zero_aux_relation_cells.json"


def _bits(*values: int) -> int:
  return sum(value << index for index, value in enumerate(values))


def definitions() -> tuple[tuple[str, int, int, tuple[int, ...]], ...]:
  and_value = tuple(int(bool((row & 1) and (row & 2))) for row in range(4))
  majority = tuple(int(row.bit_count() >= 2) for row in range(8))
  result = [
    ("and", 2, 1, and_value),
    ("and_duplicate", 2, 2, tuple(_bits(v, v) for v in and_value)),
    ("majority", 3, 1, majority),
    ("majority_duplicate", 3, 2, tuple(_bits(v, v) for v in majority)),
    ("half_adder", 2, 2, tuple(row.bit_count() for row in range(4))),
    ("full_adder", 3, 2, tuple(row.bit_count() for row in range(8))),
    (
      "full_adder_duplicate_carry", 3, 3,
      tuple(
        _bits(row.bit_count() & 1, row.bit_count() >> 1, row.bit_count() >> 1)
        for row in range(8)
      ),
    ),
  ]
  # Complete parity-companion census: these are the five safe-permutation
  # classes for which exposed 3-input parity plus two Boolean companions has
  # a zero-hidden-auxiliary max-Q2 relation.  The companion codes are scalar
  # truth tables in LSB-first input-word order.
  for parity_complement, first, second in (
      (False, 142, 178),
      (False, 142, 232),
      (False, 142, 142),
      (False, 232, 232),
      (True, 43, 212),
  ):
    words = tuple(
      _bits(
        (row.bit_count() & 1) ^ parity_complement,
        (first >> row) & 1,
        (second >> row) & 1,
      )
      for row in range(8)
    )
    result.append((
      f"parity_companions_{int(parity_complement)}_{first}_{second}",
      3, 3, words,
    ))
  for inputs in range(4, 7):
    outputs = (inputs + 1).bit_length()
    result.append((
      f"popcount_{inputs}_binary", inputs, outputs,
      tuple(row.bit_count() for row in range(1 << inputs)),
    ))
  result.append((CELL_ID,5,3,mux_counter_output_words()))
  return tuple(result)


def main() -> None:
  records = []
  for identifier, inputs, outputs, words in definitions():
    result = (compile_mux_counter_cell() if identifier == CELL_ID else
      synthesize_zero_auxiliary_relation_qubo(inputs, outputs, words))
    record = result.record()
    record["id"] = identifier
    if identifier == CELL_ID:
      record.update(cell_metadata())
    records.append(record)
  payload = {
    "format": "cryptoqubo.zero-aux-relation-cells.v1",
    "scope": "complete deterministic exposed-output relation ILPs",
    "records": records,
  }
  OUTPUT.parent.mkdir(parents=True, exist_ok=True)
  temporary = OUTPUT.with_suffix(OUTPUT.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(OUTPUT)
  lines = [
    "# Exact zero-hidden-auxiliary multi-output QUBO cells",
    "# id inputs outputs status maxQ nnz L1 gap",
  ]
  for record in records:
    lines.append(
      f"id={record['id']} inputs={record['input_count']} "
      f"outputs={record['output_count']} status={record['status']} "
      f"maxQ={record['maximum_absolute_coefficient']} "
      f"nnz={record['nonzero_coefficients']} L1={record['l1_norm']} "
      f"gap={record['positive_gap']}"
    )
  OUTPUT.with_suffix(".txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
  print(f"wrote {len(records)} exact exposed-output cells")


if __name__ == "__main__":
  main()
