#!/usr/bin/env python3
"""Export a solver-free max-Q=2 dyadic inverse-DAG leaf certificate."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  direct_power_of_two_unit_product_qubo_q2,
  qubo_energy,
)


def graph_metrics(coefficients, variables: int) -> dict:
  pair_values = coefficients[
    variables: variables + variables * (variables - 1) // 2
  ]
  degrees = [0] * variables
  edge_count = 0
  position = 0
  for first in range(variables):
    for second in range(first + 1, variables):
      if pair_values[position]:
        edge_count += 1
        degrees[first] += 1
        degrees[second] += 1
      position += 1
  return {
    "nonzero_coefficients": sum(value != 0 for value in coefficients),
    "quadratic_couplers": edge_count,
    "maximum_logical_degree": max(degrees, default=0),
    "coefficient_l1": sum(map(abs, coefficients)),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("exponent", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  problem, encoding = direct_power_of_two_unit_product_qubo_q2(
    args.exponent, args.target
  )
  coefficients = tuple(map(int, encoding.coefficients))
  if encoding.nsubs != 0 or max(map(abs, coefficients), default=0) > 2:
    raise AssertionError("constructor violated its max-Q=2/zero-aux contract")
  if encoding.zero_witnesses:
    expected = {
      (residue, problem.target * pow(residue, -1, problem.modulus)
       % problem.modulus)
      for residue in range(1, problem.modulus, 2)
    }
    observed = set()
    for semantic, original, auxiliary in encoding.zero_witnesses:
      if auxiliary or problem.residues(original) != semantic:
        raise AssertionError("malformed symbolic witness")
      if semantic[0] * semantic[1] % problem.modulus != problem.target:
        raise AssertionError("witness decodes outside the inverse relation")
      if qubo_energy(coefficients, original, ()) != 0:
        raise AssertionError("symbolic witness has nonzero energy")
      observed.add(tuple(semantic))
    if observed != expected:
      raise AssertionError("symbolic witness set misses a unit semantic")

  payload = {
    "format": "cryptoqubo.dyadic-inverse-dag-leaf.v1",
    "status": "sat",
    "proof": (
      "composition of exhaustively checked nonnegative fixed/copy/"
      "duplicated-AND/duplicated-majority tiles; symbolic unit-chart "
      "coverage and zero-energy witnesses"
    ),
    "compiler": "direct_power_of_two_unit_product_qubo_q2",
    "exponent": args.exponent,
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "original_bits": problem.n,
    "auxiliary_bits": encoding.nsubs,
    "max_abs_coefficient": max(map(abs, coefficients), default=0),
    **graph_metrics(coefficients, problem.n),
    "coefficients": list(coefficients),
    "zero_witnesses": [
      [list(semantic), list(original), list(auxiliary)]
      for semantic, original, auxiliary in encoding.zero_witnesses
    ],
    "message": encoding.message,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    key: payload[key] for key in (
      "modulus", "original_bits", "auxiliary_bits",
      "max_abs_coefficient", "quadratic_couplers",
      "maximum_logical_degree", "nonzero_coefficients",
    )
  }, indent=2))


if __name__ == "__main__":
  main()
