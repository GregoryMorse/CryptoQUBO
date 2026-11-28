#!/usr/bin/env python3
"""Use the complete max-Q2 parity-cell alphabet to compress the 1024 chart.

One run removes four of the six incumbent majority states, retains two, and
inserts the three exposed outputs of one of the five exactly classified
max-Q2 parity-companion cells.  Input permutations are enumerated; no input or
output complementation is assumed coefficient-safe.  A successful lane has
at most 18 + 2 + 3 = 23 chart variables and is verified on all odd residues.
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


PARITY_CELLS = (
  (False, 142, 178),
  (False, 142, 232),
  (False, 142, 142),
  (False, 232, 232),
  (True, 43, 212),
)


def _scalar(code: int, word: int) -> int:
  return (code >> word) & 1


def candidate_pool(retained: tuple[int, ...]) -> tuple[dict, ...]:
  raw = tuple(_raw_column(bit) for bit in range(WIDTH))
  seeds = seed_columns()
  signals = raw + tuple(seeds[index] for index in retained)
  names = tuple(f"x{bit}" for bit in range(WIDTH)) + tuple(
    f"s{index}" for index in retained
  )
  existing = set(signals)
  candidates: dict[tuple[bytes, ...], dict] = {}
  for selected in itertools.permutations(range(len(signals)), 3):
    inputs = tuple(signals[index] for index in selected)
    for parity_complement, first, second in PARITY_CELLS:
      output_rows = [[], [], []]
      for row in range(ROWS):
        word = sum(inputs[bit][row] << bit for bit in range(3))
        output_rows[0].append((word.bit_count() & 1) ^ parity_complement)
        output_rows[1].append(_scalar(first, word))
        output_rows[2].append(_scalar(second, word))
      outputs = tuple(bytes(values) for values in output_rows)
      novel = tuple(sorted(set(outputs) - existing))
      if not novel:
        continue
      previous = candidates.get(novel)
      record = {
        "cell": f"parity_companions_{int(parity_complement)}_{first}_{second}",
        "inputs": [names[index] for index in selected],
        "outputs": outputs,
        "novel_columns": novel,
        "novel_output_count": len(novel),
        "local_maxQ": 2,
        "local_zero_hidden_auxiliary": True,
      }
      if previous is None or (record["cell"], record["inputs"]) < (
          previous["cell"], previous["inputs"]
      ):
        candidates[novel] = record
  return tuple(candidates.values())


def solve(
    removed: tuple[int, int, int, int], timeout: float, threads: int, seed: int,
) -> dict:
  del threads, seed  # arithmetic membership is deterministic and solver-free
  from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system

  retained = tuple(index for index in range(6) if index not in removed)
  seeds = seed_columns()
  candidates = candidate_pool(retained)
  targets = tuple(pow(1 + 2 * row, -1, MODULUS) for row in range(ROWS))
  started = time.monotonic()
  raw = tuple(_raw_column(bit) for bit in range(WIDTH))
  constant = bytes([1]) * ROWS
  base_columns = (
    constant,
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
    "format": "cryptoqubo.dyadic1024-seeded-parity-companion-cut.v1",
    "backend": "solver-free-power-two-unit-elimination",
    "modulus": MODULUS,
    "removed_seed_states": list(removed),
    "retained_seed_states": list(retained),
    "candidate_cells": len(candidates),
    "tested_candidate_cells": tested,
    "candidate_novel_output_histogram": {
      str(count): sum(c["novel_output_count"] == count for c in candidates)
      for count in (1, 2, 3)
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
    serial = dict(chosen)
    serial["outputs"] = [column.hex() for column in chosen["outputs"]]
    serial["novel_columns"] = [column.hex() for column in chosen["novel_columns"]]
    result.update({
      "verified": verified,
      "total_chart_variables": 2 * WIDTH + len(retained) + chosen["novel_output_count"],
      "left_offset": offset_value,
      "raw_weights": raw_values,
      "retained_weights": retained_values,
      "output_weights": output_values,
      "replacement_cell": serial,
      "smith_diagonal": list(solution.smith_diagonal),
    })
    if not verified:
      raise AssertionError("saved parity-cell chart failed exhaustive verification")
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--removed", required=True, help="four comma-separated seed indices")
  parser.add_argument("--timeout", type=float, default=900.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  removed = tuple(sorted(map(int, args.removed.split(","))))
  if len(removed) != 4 or len(set(removed)) != 4 or not all(0 <= i < 6 for i in removed):
    raise ValueError("--removed must name four distinct indices in 0..5")
  result = solve(removed, args.timeout, args.threads, args.seed)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: result.get(key) for key in (
    "removed_seed_states", "candidate_cells", "status", "verified",
    "total_chart_variables", "seconds", "nodes",
  )}))


if __name__ == "__main__":
  main()
