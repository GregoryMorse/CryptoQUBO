#!/usr/bin/env python3
"""Two-output cut resubstitution for the verified modulus-1024 inverse chart.

The incumbent chart has nine raw input/output-copy coordinates and six
majority-state coordinates (24 physical chart variables in total).  This
search removes three state coordinates, retains the other three, and inserts
one deterministic two-output relation cell:

* half adder: ``(a,b) -> (a xor b, a and b)``;
* full adder: ``(a,b,c) -> (a xor b xor c, majority(a,b,c))``.

All input phases are enumerated.  Output complementation and output order are
canonicalized because both are free changes of affine chart coordinates.  The
two outputs are exposed and reusable, so the emitted circuit has no hidden
auxiliary variables.  A SAT result has at most 23 chart variables and is
exhaustively checked on all 512 odd residues modulo 1024.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from search_dyadic1024_seeded_cut_resubstitution import (
  MODULUS,
  ROWS,
  WIDTH,
  _raw_column,
  seed_columns,
)


def _canonical_column(values: bytes) -> tuple[bytes, bool]:
  complement = bytes(1 - value for value in values)
  return (values, False) if values <= complement else (complement, True)


def _canonical_outputs(
    outputs: tuple[tuple[str, bytes], tuple[str, bytes]],
) -> tuple[tuple[bytes, bytes], tuple[dict, dict]]:
  normalized = []
  for name, values in outputs:
    column, complemented = _canonical_column(values)
    normalized.append((column, {"name": name, "complemented": complemented}))
  normalized.sort(key=lambda item: item[0])
  return (
    (normalized[0][0], normalized[1][0]),
    (normalized[0][1], normalized[1][1]),
  )


def candidate_pool(retained: tuple[int, ...]) -> tuple[dict, ...]:
  raw = tuple(_raw_column(bit) for bit in range(WIDTH))
  seeds = seed_columns()
  signals = raw + tuple(seeds[index] for index in retained)
  names = tuple(f"x{bit}" for bit in range(WIDTH)) + tuple(
    f"s{index}" for index in retained
  )
  existing = set(signals)
  candidates: dict[tuple[bytes, ...], dict] = {}

  def retain_candidate(
      *, cell: str, selected: tuple[int, ...], phases: int,
      outputs: tuple[tuple[str, bytes], tuple[str, bytes]],
  ) -> None:
    columns, output_metadata = _canonical_outputs(outputs)
    novel = tuple(column for column in columns if column not in existing)
    novel = tuple(dict.fromkeys(novel))
    if not novel:
      return
    key = novel
    record = {
      "cell": cell,
      "inputs": [names[index] for index in selected],
      "input_complements": [
        bool(phases & (1 << position)) for position in range(len(selected))
      ],
      "outputs": list(output_metadata),
      "novel_columns": novel,
      "novel_output_count": len(novel),
      "base_cell_maxQ": 4,
      "transformed_cell_coefficient_polish_pending": True,
    }
    previous = candidates.get(key)
    if previous is None or (
        record["novel_output_count"], record["cell"], record["inputs"]
    ) < (
        previous["novel_output_count"], previous["cell"], previous["inputs"]
    ):
      candidates[key] = record

  for selected in itertools.combinations(range(len(signals)), 2):
    for phases in range(4):
      left = signals[selected[0]]
      right = signals[selected[1]]
      a = bytes(value ^ bool(phases & 1) for value in left)
      b = bytes(value ^ bool(phases & 2) for value in right)
      parity = bytes(a[row] ^ b[row] for row in range(ROWS))
      carry = bytes(a[row] & b[row] for row in range(ROWS))
      retain_candidate(
        cell="half_adder", selected=selected, phases=phases,
        outputs=(("sum", parity), ("carry", carry)),
      )

  for selected in itertools.combinations(range(len(signals)), 3):
    for phases in range(8):
      columns = tuple(
        bytes(
          value ^ bool(phases & (1 << position))
          for value in signals[index]
        )
        for position, index in enumerate(selected)
      )
      parity = bytes(
        columns[0][row] ^ columns[1][row] ^ columns[2][row]
        for row in range(ROWS)
      )
      carry = bytes(
        columns[0][row] + columns[1][row] + columns[2][row] >= 2
        for row in range(ROWS)
      )
      retain_candidate(
        cell="full_adder", selected=selected, phases=phases,
        outputs=(("sum", parity), ("carry", carry)),
      )
  return tuple(candidates.values())


def solve(
    removed: tuple[int, int, int], timeout: float, threads: int, seed: int,
) -> dict:
  del threads, seed
  from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system

  retained = tuple(index for index in range(6) if index not in removed)
  seeds = seed_columns()
  candidates = candidate_pool(retained)
  targets = tuple(pow(1 + 2 * row, -1, MODULUS) for row in range(ROWS))
  started = time.monotonic()
  raw = tuple(_raw_column(bit) for bit in range(WIDTH))
  base_columns = (
    bytes([1]) * ROWS,
    *raw,
    *(seeds[state] for state in retained),
  )
  chosen = None
  solution = None
  tested = 0
  for candidate in candidates:
    if time.monotonic() - started >= timeout:
      break
    columns = base_columns + tuple(candidate["novel_columns"])
    matrix = tuple(
      tuple(column[row] for column in columns)
      for row in range(ROWS)
    )
    tested += 1
    recovered = solve_power_of_two_modular_linear_system(
      matrix, targets, MODULUS
    )
    if recovered is not None:
      chosen = candidate
      solution = recovered
      break
  elapsed = time.monotonic() - started
  status = "sat" if solution is not None else (
    "unsat" if tested == len(candidates) else "unknown"
  )
  result = {
    "format": "cryptoqubo.dyadic1024-seeded-relation-cut.v1",
    "backend": "solver-free-power-two-unit-elimination",
    "modulus": MODULUS,
    "removed_seed_states": list(removed),
    "retained_seed_states": list(retained),
    "candidate_relations": len(candidates),
    "tested_candidate_relations": tested,
    "candidate_novel_output_histogram": {
      str(count): sum(c["novel_output_count"] == count for c in candidates)
      for count in (1, 2)
    },
    "status": status,
    "seconds": elapsed,
    "nodes": 0.0,
  }
  if solution is not None and chosen is not None:
    values = solution.particular
    offset_value = values[0]
    raw_values = list(values[1:1 + WIDTH])
    retained_values = list(values[1 + WIDTH:1 + WIDTH + len(retained)])
    output_values = list(values[1 + WIDTH + len(retained):])
    verified = all(
      (
        offset_value
        + sum(((row >> bit) & 1) * raw_values[bit] for bit in range(WIDTH))
        + sum(
          seeds[state][row] * retained_values[local]
          for local, state in enumerate(retained)
        )
        + sum(
          column[row] * output_values[index]
          for index, column in enumerate(chosen["novel_columns"])
        )
      ) % MODULUS == targets[row]
      for row in range(ROWS)
    )
    serial_candidate = dict(chosen)
    serial_candidate["novel_columns"] = [column.hex() for column in chosen["novel_columns"]]
    result.update({
      "verified": verified,
      "total_chart_variables": 2 * WIDTH + len(retained) + chosen["novel_output_count"],
      "left_offset": offset_value,
      "raw_weights": raw_values,
      "retained_weights": retained_values,
      "output_weights": output_values,
      "replacement_relation": serial_candidate,
      "smith_diagonal": list(solution.smith_diagonal),
    })
    if not verified:
      raise AssertionError("saved relation-cut chart failed exhaustive verification")
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--removed", required=True, help="three comma-separated seed indices")
  parser.add_argument("--timeout", type=float, default=900.0)
  parser.add_argument("--threads", type=int, default=6)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  removed = tuple(sorted(map(int, args.removed.split(","))))
  if len(removed) != 3 or len(set(removed)) != 3 or not all(0 <= i < 6 for i in removed):
    raise ValueError("--removed must name three distinct indices in 0..5")
  result = solve(removed, args.timeout, args.threads, args.seed)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: result.get(key) for key in (
    "removed_seed_states", "candidate_relations", "status", "verified",
    "total_chart_variables", "seconds", "nodes",
  )}))


if __name__ == "__main__":
  main()
