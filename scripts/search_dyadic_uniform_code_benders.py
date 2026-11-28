#!/usr/bin/env python3
"""Farkas-Benders search for one uniform five-weight contribution codebook."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import sys
import time

import numpy as np
from scipy import sparse


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import evaluate_qubo  # noqa: E402
from scripts.search_dyadic_contribution_codebook import _target  # noqa: E402
from scripts.search_dyadic_contribution_stripped import _lift  # noqa: E402
from scripts.search_dyadic_five_state_transversal_benders import (  # noqa: E402
  _greedy_shrink_core,
  _oracle,
)


def _bits(value: int, width: int) -> tuple[int, ...]:
  return tuple((value >> shift) & 1 for shift in range(width - 1, -1, -1))


def _parse_weights(text: str) -> tuple[int, ...]:
  result = tuple(int(part) % 16 for part in text.split(","))
  if len(result) != 5:
    raise argparse.ArgumentTypeError("five comma-separated weights required")
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--weights", type=_parse_weights, required=True)
  parser.add_argument("--timeout", type=float, default=30)
  parser.add_argument("--no-shrink", action="store_true")
  parser.add_argument("--resume", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  from pysat.solvers import Solver

  _table, codes, _seeds, offset, inputs, _states = _target()
  state_bits = tuple(_bits(state, 5) for state in range(32))
  decoded = tuple(
    sum(weight * bit for weight, bit in zip(args.weights, bits)) % 16
    for bits in state_bits
  )
  counts = Counter(decoded)
  if set(counts) != set(range(16)) or set(counts.values()) != {2}:
    raise ValueError("this solver requires exactly two labels per residue")
  labels = tuple(
    tuple(state for state, residue in enumerate(decoded)
          if residue == codes[input_word])
    for input_word in range(64)
  )
  width = 11
  cube = np.arange(1 << width, dtype=np.uint32)
  bits = ((cube[:, None] >> np.arange(width - 1, -1, -1,
                                      dtype=np.uint32)) & 1).astype(np.int8)
  columns = [np.ones(len(bits), dtype=np.int8)]
  columns.extend(bits[:, index] for index in range(width))
  columns.extend(bits[:, first] * bits[:, second]
                 for first in range(width)
                 for second in range(first + 1, width))
  features = sparse.csr_matrix(np.column_stack(columns))
  margins = np.empty(len(bits), dtype=np.float64)
  for input_word in range(64):
    for state in range(32):
      margins[(input_word << 5) | state] = int(
        decoded[state] != codes[input_word]
      )
  packed = tuple(range(64))

  started = time.monotonic()
  conflicts = []
  imported_conflicts = 0
  iterations = 0
  coefficients = None
  status = "unknown"
  solver = Solver(name="glucose421")
  # Establish all 64 chart variables before the first conflict clause exists.
  solver.add_clause([64, -64])
  try:
    if args.resume:
      previous = json.loads(args.resume.read_text(encoding="utf-8"))
      if tuple(previous.get("weights_mod16", ())) != args.weights:
        raise ValueError("resume record belongs to a different codebook")
      for conflict in previous.get("conflicts", ()):
        rows = tuple(map(int, conflict["rows"]))
        selected = tuple(map(int, conflict["choices"]))
        if not rows or len(rows) != len(selected):
          raise ValueError("malformed imported conflict")
        solver.add_clause([
          row + 1 if choice == 0 else -(row + 1)
          for row, choice in zip(rows, selected)
        ])
        conflicts.append({"rows": list(rows), "choices": list(selected)})
      imported_conflicts = len(conflicts)
    while time.monotonic() - started < args.timeout:
      if not solver.solve():
        status = "unsat"
        break
      model = solver.get_model()
      choices = tuple(int(model[row] > 0) for row in range(64))
      remaining = args.timeout - (time.monotonic() - started)
      oracle_status, candidate, core = _oracle(
        bits, features, margins, labels, packed, choices, remaining,
      )
      iterations += 1
      if oracle_status == "sat":
        coefficients = tuple(map(int, candidate))
        status = "sat"
        break
      if oracle_status != "infeasible":
        break
      if not args.no_shrink and time.monotonic() - started < args.timeout:
        core = _greedy_shrink_core(
          features, margins, labels, packed, choices, core,
        )
      core = tuple(sorted(set(core)))
      if not core:
        raise AssertionError("empty infeasible core")
      conflicts.append({
        "rows": list(core),
        "choices": [choices[row] for row in core],
      })
      solver.add_clause([
        row + 1 if choices[row] == 0 else -(row + 1) for row in core
      ])
  finally:
    solver.delete()

  full = None
  verified = False
  if coefficients is not None:
    full = _lift(coefficients)
    for input_word in range(512):
      zero = False
      for state in range(32):
        value = evaluate_qubo(full, (*_bits(input_word, 9), *state_bits[state]))
        valid = decoded[state] == codes[input_word]
        if value < 0 or (not valid and value < 1):
          raise AssertionError((input_word, state, value, valid))
        zero |= valid and value == 0
      if not zero:
        raise AssertionError((input_word, "missing zero"))
    verified = True

  payload = {
    "format": "cryptoqubo.dyadic-uniform-code-benders.v1",
    "status": status,
    "verified": verified,
    "weights_mod16": list(args.weights),
    "decoder_state_weights": [64 * weight for weight in args.weights],
    "decoder_offset": offset,
    "decoder_input_weights": [signal.weight for signal in reversed(inputs)],
    "total_logical_variables": 23,
    "radix_variables": 23,
    "auxiliary_variables": 0,
    "coefficients": list(full) if full is not None else None,
    "maximum_absolute_coefficient": (
      max(map(abs, full)) if full is not None else None
    ),
    "nnz": sum(value != 0 for value in full) if full is not None else None,
    "iterations": iterations,
    "imported_conflicts": imported_conflicts,
    "conflict_count": len(conflicts),
    "conflicts": conflicts,
    "elapsed_seconds": time.monotonic() - started,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "weights_mod16", "maximum_absolute_coefficient",
    "nnz", "iterations", "conflict_count", "elapsed_seconds",
  )}))


if __name__ == "__main__":
  main()
