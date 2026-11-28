#!/usr/bin/env python3
"""Search exact-cost arbitrary-depth generalized gates for modular maps."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.generalized_gate_synthesis import (
  synthesize_generalized_gate_circuit,
  truth_columns_from_values,
)
from compiler.generalized_gate_qubo import compile_generalized_gate_qubo
from compiler.modular_logic_synthesis import (
  canonical_modular_domain_auxiliaries,
  canonical_modular_function,
)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("moduli", nargs="+", type=int)
  parser.add_argument(
    "--relation",
    choices=("fixed_product", "square", "both"),
    default="both",
  )
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--max-gates", type=int, default=8)
  parser.add_argument("--max-fanin", type=int, default=7)
  parser.add_argument("--beam-width", type=int, default=256)
  parser.add_argument("--pool-limit", type=int, default=12)
  parser.add_argument("--branch-limit", type=int, default=256)
  parser.add_argument("--time-limit", type=float, default=60)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  relations = (
    ("fixed_product", "square")
    if args.relation == "both" else (args.relation,)
  )
  rows = []
  for modulus in args.moduli:
    for relation in relations:
      bits, partial = canonical_modular_function(
        modulus,
        relation=relation,
        target=args.target if relation == "fixed_product" else None,
      )
      values = tuple(0 if value is None else value for value in partial)
      care = sum(
        1 << row for row, value in enumerate(partial) if value is not None
      )
      started = perf_counter()
      result = synthesize_generalized_gate_circuit(
        bits,
        truth_columns_from_values(values, bits),
        max_gates=args.max_gates,
        max_fanin=min(args.max_fanin, bits + args.max_gates),
        beam_width=args.beam_width,
        pool_limit=args.pool_limit,
        branch_limit=args.branch_limit,
        time_limit=args.time_limit,
        care_mask=care,
      )
      domain = canonical_modular_domain_auxiliaries(
        modulus, relation=relation
      )
      row = {
        "modulus": modulus,
        "relation": relation,
        "target": (
          args.target % modulus if relation == "fixed_product" else None
        ),
        "input_bits": bits,
        "output_bits": bits,
        "status": result.status,
        "domain_auxiliaries": domain,
        "explored_states": result.explored_states,
        "generated_gates": result.generated_gates,
        "seconds": perf_counter() - started,
        "message": result.message,
      }
      if result.circuit is not None:
        for input_value, expected in enumerate(partial):
          if expected is None:
            continue
          input_assignment = tuple(
            (input_value >> bit) & 1 for bit in range(bits)
          )
          actual = sum(
            bit << output
            for output, bit in enumerate(
              result.circuit.evaluate(input_assignment)
            )
          )
          if actual != expected:
            raise AssertionError(
              f"generalized circuit failed at input {input_value}"
            )
        row["circuit_cost"] = asdict(result.circuit.cost)
        compiled = compile_generalized_gate_qubo(result.circuit)
        coefficients = (
          (compiled.offset,)
          + compiled.linear
          + tuple(term[2] for term in compiled.quadratic)
        )
        row["compiled_circuit_qubo"] = {
          "variables": len(compiled.variables),
          "auxiliary_variables": compiled.auxiliary_variables,
          "maximum_absolute_coefficient": max(map(abs, coefficients)),
          "nonzero_linear_terms": sum(
            coefficient != 0 for coefficient in compiled.linear
          ),
          "nonzero_quadratic_terms": len(compiled.quadratic),
        }
        row["total_auxiliary_upper_bound"] = (
          result.circuit.cost.total_auxiliaries + domain
        )
        row["gates"] = [
          {
            "output": gate.output,
            "operation": gate.operation,
            "inputs": [
              {"wire": item.wire, "inverted": item.inverted}
              for item in gate.inputs
            ],
            "output_inverted": gate.output_inverted,
          }
          for gate in result.circuit.gates
        ]
        row["output_bindings"] = [
          {"wire": item.wire, "inverted": item.inverted}
          for item in result.circuit.output_bindings
        ]
      rows.append(row)
      print(json.dumps({
        key: row.get(key) for key in (
          "modulus",
          "relation",
          "status",
          "total_auxiliary_upper_bound",
          "domain_auxiliaries",
          "explored_states",
          "generated_gates",
          "seconds",
        )
      }), flush=True)

  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({
      "format": "cryptoqubo.generalized-gate-modular-benchmark",
      "search": {
        "max_gates": args.max_gates,
        "max_fanin": args.max_fanin,
        "beam_width": args.beam_width,
        "pool_limit": args.pool_limit,
        "branch_limit": args.branch_limit,
        "time_limit": args.time_limit,
      },
      "rows": rows,
    }, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
  main()
