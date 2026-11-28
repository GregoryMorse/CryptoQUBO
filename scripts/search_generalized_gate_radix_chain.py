#!/usr/bin/env python3
"""Direct weighted-MaxSAT generalized-gate search for one radix relation."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.generalized_gate_chain_maxsat import (
  synthesize_generalized_gate_chain_maxsat,
)
from compiler.generalized_gate_qubo import compile_generalized_gate_qubo
from scripts.benchmark_generalized_gate_radix import allowed_values, basis


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--left-basis", required=True, type=basis)
  parser.add_argument("--right-basis", required=True, type=basis)
  parser.add_argument(
    "--relation", choices=("fixed_product", "square"), default="square"
  )
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--max-gates", type=int, required=True)
  parser.add_argument("--auxiliary-budget", type=int)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  allowed = allowed_values(
    args.modulus,
    args.left_basis,
    args.right_basis,
    relation=args.relation,
    target=args.target % args.modulus,
  )
  care = sum(
    1 << row for row, patterns in enumerate(allowed) if patterns
  )
  result = synthesize_generalized_gate_chain_maxsat(
    len(args.left_basis),
    len(args.right_basis),
    allowed,
    max_gates=args.max_gates,
    care_mask=care,
    max_auxiliary_cost=args.auxiliary_budget,
  )
  payload = {
    "format": "cryptoqubo.generalized-gate-radix-chain",
    "modulus": args.modulus,
    "relation": args.relation,
    "target": (
      None if args.relation == "square" else args.target % args.modulus
    ),
    "left_basis": args.left_basis,
    "right_basis": args.right_basis,
    "max_gates": args.max_gates,
    "auxiliary_budget": args.auxiliary_budget,
    "status": result.status,
    "message": result.message,
    "solver_variables": result.explored_states,
    "hard_clauses": result.generated_gates,
    "seconds": result.elapsed,
  }
  if result.circuit is not None:
    compiled = compile_generalized_gate_qubo(result.circuit)
    coefficients = (
      (compiled.offset,)
      + compiled.linear
      + tuple(term[2] for term in compiled.quadratic)
    )
    payload.update({
      "circuit_cost": asdict(result.circuit.cost),
      "total_variables": (
        len(args.left_basis) + len(args.right_basis)
        + compiled.auxiliary_variables
      ),
      "maximum_absolute_coefficient": max(map(abs, coefficients)),
      "nonzero_quadratic_terms": len(compiled.quadratic),
      "qubo": {
        "variables": list(compiled.variables),
        "semantic_variables": compiled.semantic_variables,
        "auxiliary_variables": compiled.auxiliary_variables,
        "offset": compiled.offset,
        "linear": list(compiled.linear),
        "quadratic": [list(term) for term in compiled.quadratic],
      },
      "gates": [
        {
          "output": gate.output,
          "operation": gate.operation,
          "inputs": [asdict(item) for item in gate.inputs],
          "output_inverted": gate.output_inverted,
        }
        for gate in result.circuit.gates
      ],
      "output_bindings": [
        asdict(binding) for binding in result.circuit.output_bindings
      ],
    })
  rendered = json.dumps(payload, indent=2) + "\n"
  print(rendered, end="", flush=True)
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(args.output.suffix + ".tmp")
    temporary.write_text(rendered, encoding="utf-8")
    temporary.replace(args.output)


if __name__ == "__main__":
  main()
