#!/usr/bin/env python3
"""Exact one-bit synthesis after stripping three free r=10 input ports."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import evaluate_qubo, qubo_coefficient_count  # noqa: E402
from sat_qubo.bool_qubo_synthesis import sat_ideal_qubo_encoding  # noqa: E402
from scripts.search_dyadic_contribution_codebook import _target  # noqa: E402


def _unpack(coefficients, width):
  terms = {(): coefficients[0]}
  for index in range(width):
    terms[index,] = coefficients[1 + index]
  position = 1 + width
  for first in range(width):
    for second in range(first + 1, width):
      terms[first, second] = coefficients[position]
      position += 1
  return terms


def _pack(terms, width):
  result = [terms.get((), 0)]
  result.extend(terms.get((index,), 0) for index in range(width))
  result.extend(terms.get((first, second), 0)
                for first in range(width)
                for second in range(first + 1, width))
  return tuple(result)


def _lift(coefficients):
  # Truth-table integer order is MSB first.  Source signal x0 is the row LSB,
  # so the full predicate order is x8..x0.  The contribution depends on
  # x5..x0, i.e. full positions 3..8.
  # Reduced order: x5..x0,c3,c2,c1,c0,a (11 variables).
  # Full order:    x8..x0,c3,c2,c1,c0,a (14 variables).
  mapping = tuple(range(3, 9)) + tuple(range(9, 14))
  reduced = _unpack(coefficients, 11)
  full = {(): reduced.get((), 0)}
  for term, value in reduced.items():
    if not term:
      continue
    full[tuple(mapping[index] for index in term)] = value
  packed = _pack(full, 14)
  if len(packed) != qubo_coefficient_count(14):
    raise AssertionError("lifted coefficient dimension mismatch")
  return packed


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--timeout", type=float, default=900)
  parser.add_argument("--maximum-iterations", type=int)
  parser.add_argument("--no-minimize-conflicts", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  _table, codes, _seeds, offset, inputs, _states = _target()
  if any(codes[row] != codes[row & 63] for row in range(512)):
    raise AssertionError("the claimed three input ports are not free")
  reduced_table = [False] * (1 << 10)
  for input_word in range(64):
    reduced_table[(input_word << 4) | codes[input_word]] = True

  def predicate(*bits):
    word = sum(int(bit) << (len(bits) - 1 - index)
               for index, bit in enumerate(bits))
    return reduced_table[word]

  result = sat_ideal_qubo_encoding(
    predicate, 10, 1, timeout=args.timeout,
    max_sat_iterations=args.maximum_iterations,
    minimize_conflicts=not args.no_minimize_conflicts,
    integer_coefficients=True,
  )
  full_coefficients = None
  verified = False
  if result.status == "sat" and result.coefficients_integral:
    full_coefficients = _lift(tuple(map(int, result.coefficients)))
    # Exhaust the 13 visible ports.  The fourteenth variable is the synthesized
    # auxiliary and is minimized explicitly below; do not accidentally count it
    # both as an input bit and as a minimized state.
    for word in range(1 << 13):
      bits = tuple((word >> (12 - index)) & 1 for index in range(13))
      input_word = sum(bits[index] << (8 - index) for index in range(9))
      code = sum(bits[9 + index] << (3 - index) for index in range(4))
      expected = code == codes[input_word]
      energies = []
      for auxiliary in (0, 1):
        row = (*bits[:13], auxiliary)
        energies.append(evaluate_qubo(full_coefficients, row))
      if min(energies) < 0 or ((min(energies) == 0) != expected):
        raise AssertionError(f"lifted full relation failed at row {word}")
    verified = True
  payload = {
    "format": "cryptoqubo.dyadic-contribution-stripped.v1",
    "status": result.status,
    "verified": verified,
    "free_input_ports": [0, 1, 2],
    "free_source_signals": ["x8", "x7", "x6"],
    "reduced_relation_variables": 11,
    "full_relation_variables": 14,
    "total_radix_variables": 23,
    "decoder_offset": offset,
    "decoder_input_weights": [signal.weight for signal in reversed(inputs)],
    "decoder_state_weights": [512, 256, 128, 64, 0],
    "reduced_coefficients": (list(result.coefficients)
                             if result.coefficients else None),
    "coefficients": list(full_coefficients) if full_coefficients else None,
    "auxiliary_truth_masks": list(result.substitutions or ()),
    "maximum_absolute_coefficient": (
      max(map(abs, full_coefficients)) if full_coefficients else None
    ),
    "nnz": (sum(value != 0 for value in full_coefficients)
            if full_coefficients else None),
    "sat_variables": result.sat_variables,
    "sat_iterations": result.sat_iterations,
    "lp_checks": result.lp_checks,
    "conflict_count": len(result.conflicts),
    "clause_count": len(result.cnf),
    "elapsed_seconds": result.elapsed_seconds,
    "message": result.message,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "total_radix_variables",
    "maximum_absolute_coefficient", "nnz", "sat_variables",
    "sat_iterations", "lp_checks", "conflict_count",
    "elapsed_seconds", "message",
  )}))


if __name__ == "__main__":
  main()
