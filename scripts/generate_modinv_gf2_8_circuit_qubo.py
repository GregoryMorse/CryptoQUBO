#!/usr/bin/env python3
"""Write the solver-free 63-auxiliary ``GF(2^8)`` inverse QUBO."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from compiler.gf2_circuit_qubo import (
  modinv_gf2_8_eliminated_xor_qubo,
  verify_modinv_gf2_8_eliminated_xor_qubo,
)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument(
    "--output",
    type=Path,
    default=Path(
      "research_results/atom_qubo/"
      "modinv-gf2-8-eliminated-xor-m63.json"
    ),
  )
  args = parser.parse_args()
  encoding = modinv_gf2_8_eliminated_xor_qubo()
  verified, message = verify_modinv_gf2_8_eliminated_xor_qubo(encoding)
  if not verified:
    raise AssertionError(message)
  payload = {
    "relation": "modinv_gf2_8",
    "status": "exact-solver-free-upper-bound",
    "semantic_variables": list(encoding.semantic_variables),
    "auxiliary_variables": list(encoding.auxiliary_variables),
    "semantic_count": len(encoding.semantic_variables),
    "auxiliary_count": encoding.auxiliary_count,
    "total_variable_count": encoding.variable_count,
    "constant": encoding.constant,
    "terms": [list(term) for term in encoding.terms],
    "nonzero_terms": len(encoding.terms),
    "maximum_absolute_coefficient": (
      encoding.maximum_absolute_coefficient
    ),
    "range_penalty_weight": encoding.range_penalty_weight,
    "atom_absolute_bound": encoding.atom_absolute_bound,
    "proof": message,
    "construction": {
      "gf2_2_multiplication_atoms": len(encoding.mul2_operations),
      "gf2_4_inverse_atoms": 1,
      "eliminated_internal_xor_wires": len(encoding.xor_operations),
      "direct_output_parity_equations": len(encoding.output_operations),
      "atom_output_wires": 22,
      "atom_hidden_witnesses": 19,
      "parity_quotient_bits": 22,
    },
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n")
  print(json.dumps({
    "output": str(args.output),
    "auxiliary_count": encoding.auxiliary_count,
    "total_variable_count": encoding.variable_count,
    "maximum_absolute_coefficient": (
      encoding.maximum_absolute_coefficient
    ),
    "verified": verified,
  }, sort_keys=True))


if __name__ == "__main__":
  main()
