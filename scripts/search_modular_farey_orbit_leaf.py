#!/usr/bin/env python3
"""Test canonical Farey-orbit state coordinates for a modular inverse leaf.

For a valid target-one row, ``x*y - p*q = 1``.  Hence the matrix
``[[x, p], [q, y]]`` has determinant one, and the valid rows are closed under
operand exchange and simultaneous residue complementation.  The signs of
``x-y`` and ``x+y-p`` label the resulting Klein-four orbit without learning a
Boolean state function from a solver.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict
import itertools
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import (
  synthesize_fixed_witness_qubo,
  verify_fixed_witness_qubo,
)
from scripts.extract_modular_quotient_farkas import _bounded_weights, _encode


def farey_orbit_state(modulus: int, left: int, right: int) -> tuple[int, int]:
  """Return the two canonical affine-orbit coordinates.

  Boundary rows are assigned zero.  Complementing either coordinate only
  renames a QUBO state bit and therefore cannot affect exposure feasibility.
  """

  return int(left > right), int(left + right > modulus)


def build_problem(modulus: int, target: int = 1):
  width = (modulus - 1).bit_length()
  input_count = 2 * width
  quotient_weights = _bounded_weights(modulus - 2)
  rows = tuple(itertools.product((0, 1), repeat=input_count))

  def values(row):
    return (
      sum(bit << index for index, bit in enumerate(row[:width])),
      sum(bit << index for index, bit in enumerate(row[width:])),
    )

  predicate = []
  care = []
  quotient_columns = [[] for _ in quotient_weights]
  state_columns = [[], []]
  target %= modulus
  for row in rows:
    left, right = values(row)
    cared = left < modulus and right < modulus
    valid = cared and left * right % modulus == target
    care.append(cared)
    predicate.append(valid)
    quotient = min(max(0, (left * right - target) // modulus), modulus - 2)
    for column, bit in zip(quotient_columns, _encode(quotient, quotient_weights)):
      column.append(bit)
    state = farey_orbit_state(modulus, left, right) if valid else (0, 0)
    for column, bit in zip(state_columns, state):
      column.append(bit)
  return {
    "width": width,
    "input_count": input_count,
    "quotient_weights": quotient_weights,
    "predicate": tuple(predicate),
    "care": tuple(care),
    "columns": tuple(map(tuple, quotient_columns + state_columns)),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--time-limit", type=float, default=600.0)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.modulus < 3:
    raise ValueError("modulus must be at least three")

  problem = build_problem(int(args.modulus), int(args.target))
  result = synthesize_fixed_witness_qubo(
    problem["predicate"],
    problem["input_count"],
    problem["columns"],
    time_limit=float(args.time_limit),
    eager_constraints=True,
    care_mask=problem["care"],
    threads=int(args.threads),
  )
  verification = None
  if result.status == "sat":
    valid, verification = verify_fixed_witness_qubo(
      problem["predicate"], result, care_mask=problem["care"]
    )
    if not valid:
      raise AssertionError(verification)
  payload = {
    "format": "cryptoqubo.modular-farey-orbit-leaf.v1",
    "modulus": int(args.modulus),
    "target": int(args.target) % int(args.modulus),
    "residue_bits": problem["width"],
    "quotient_weights": problem["quotient_weights"],
    "state_coordinates": ("x>y", "x+y>p"),
    "verification": verification,
    "result": asdict(result),
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(json.dumps({
    "modulus": int(args.modulus),
    "status": result.status,
    "maximum_coefficient": (
      None if result.coefficients is None
      else max(map(abs, result.coefficients))
    ),
    "nonzeros": (
      None if result.coefficients is None
      else sum(value != 0 for value in result.coefficients)
    ),
    "verification": verification,
  }))


if __name__ == "__main__":
  main()
