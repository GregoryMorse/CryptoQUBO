#!/usr/bin/env python3
"""Construct and cost-rewrite a modular map as a shared monomial DAG."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.monomial_dag_rewriting import (
  binary_modular_square_circuit,
  synthesize_monomial_dag,
)
from compiler.generalized_gate_qubo import fix_compiled_qubo_variables
from compiler.modular_logic_synthesis import (
  canonical_modular_domain_auxiliaries,
  canonical_modular_function,
  partial_function_domain_auxiliaries,
  radix_witness_function,
)
from sat_qubo.crt_budget import crt_modulus_auxiliary_allowance


def basis(value: str) -> tuple[int, ...]:
  result = tuple(int(part) for part in value.split(",") if part)
  if not result or any(weight <= 0 for weight in result):
    raise argparse.ArgumentTypeError("a radix is a nonempty positive list")
  return result


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument(
    "--relation", choices=("fixed_product", "square"), default="square"
  )
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument(
    "--predicate",
    action="store_true",
    help="synthesize the two-residue relation predicate instead of a map",
  )
  parser.add_argument("--left-basis", type=basis)
  parser.add_argument("--right-basis", type=basis)
  parser.add_argument("--trials", type=int, default=64)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--time-limit", type=float)
  parser.add_argument("--maximum-pairs", type=int, default=10_000)
  parser.add_argument("--top-divisors", type=int, default=8)
  parser.add_argument("--auxiliary-budget", type=int)
  parser.add_argument(
    "--reserved-auxiliaries",
    type=int,
    default=0,
    help="reserve part of the local budget for CRT adapters or other penalties",
  )
  parser.add_argument(
    "--crt-target-bits",
    type=int,
    help="derive this modulus's allowance from a global B*log2(B) target",
  )
  parser.add_argument("--crt-scale", type=float, default=1.0)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  if (args.left_basis is None) != (args.right_basis is None):
    parser.error("--left-basis and --right-basis must be supplied together")
  if args.auxiliary_budget is not None and args.crt_target_bits is not None:
    parser.error("choose either a fixed or CRT-derived auxiliary budget")
  if args.reserved_auxiliaries < 0:
    parser.error("--reserved-auxiliaries must be nonnegative")
  if args.predicate and args.relation != "fixed_product":
    parser.error("--predicate currently applies to fixed_product")

  if args.predicate:
    target = args.target % args.modulus
    if args.left_basis is None:
      residue_bits = (args.modulus - 1).bit_length()
      input_bits = 2 * residue_bits
      output_bits = 1
      values = tuple(
        int(
          left < args.modulus
          and right < args.modulus
          and left * right % args.modulus == target
        )
        for word in range(1 << input_bits)
        for left, right in ((
          word & ((1 << residue_bits) - 1),
          word >> residue_bits,
        ),)
      )
      map_kind = "canonical-relation-predicate"
    else:
      input_bits = len(args.left_basis) + len(args.right_basis)
      output_bits = 1
      left_count = len(args.left_basis)
      values = []
      for word in range(1 << input_bits):
        left_word = word & ((1 << left_count) - 1)
        right_word = word >> left_count
        left = sum(
          weight for bit, weight in enumerate(args.left_basis)
          if left_word & (1 << bit)
        ) % args.modulus
        right = sum(
          weight for bit, weight in enumerate(args.right_basis)
          if right_word & (1 << bit)
        ) % args.modulus
        values.append(int(left * right % args.modulus == target))
      values = tuple(values)
      map_kind = "radix-relation-predicate"
    domain_auxiliaries = 0
  elif args.left_basis is None:
    input_bits, values = canonical_modular_function(
      args.modulus,
      relation=args.relation,
      target=(
        None if args.relation == "square" else args.target
      ),
    )
    output_bits = input_bits
    map_kind = "canonical-binary"
    domain_auxiliaries = canonical_modular_domain_auxiliaries(
      args.modulus, relation=args.relation
    )
  else:
    input_bits, output_bits, values = radix_witness_function(
      args.modulus,
      args.left_basis,
      args.right_basis,
      relation=args.relation,
      target=(
        None if args.relation == "square" else args.target
      ),
    )
    map_kind = "radix-witness"
    domain_auxiliaries = partial_function_domain_auxiliaries(
      values, input_bits
    )

  fractional_allowance = None
  budget = args.auxiliary_budget
  if args.crt_target_bits is not None:
    fractional_allowance = crt_modulus_auxiliary_allowance(
      args.modulus,
      args.crt_target_bits,
      scale=args.crt_scale,
    )
    budget = math.ceil(fractional_allowance)
  reserved_auxiliaries = (
    args.reserved_auxiliaries + domain_auxiliaries
  )
  circuit_budget = (
    None if budget is None else max(0, budget - reserved_auxiliaries)
  )

  result = synthesize_monomial_dag(
    input_bits,
    values,
    output_bits,
    trials=args.trials,
    seed=args.seed,
    time_limit=args.time_limit,
    maximum_pairs=args.maximum_pairs,
    top_divisors=args.top_divisors,
    max_auxiliary_cost=circuit_budget,
    additional_circuits=(
      (binary_modular_square_circuit(input_bits),)
      if (
        map_kind == "canonical-binary"
        and args.relation == "square"
        and args.modulus == 1 << input_bits
      )
      else ()
    ),
  )
  payload = {
    "format": "cryptoqubo.modular-monomial-dag-rewrite",
    "modulus": args.modulus,
    "relation": args.relation,
    "target": (
      None if args.relation == "square" else args.target % args.modulus
    ),
    "map_kind": map_kind,
    "input_bits": input_bits,
    "output_bits": output_bits,
    "left_basis": args.left_basis,
    "right_basis": args.right_basis,
    "care_rows": sum(value is not None for value in values),
    "domain_penalty_included_in_qubo": False,
    "domain_auxiliary_upper_bound": domain_auxiliaries,
    "reserved_auxiliaries": reserved_auxiliaries,
    "search": {
      "trials": args.trials,
      "seed": args.seed,
      "time_limit": args.time_limit,
      "maximum_pairs": args.maximum_pairs,
      "top_divisors": args.top_divisors,
      "total_auxiliary_budget": budget,
      "circuit_auxiliary_budget": circuit_budget,
      "crt_target_bits": args.crt_target_bits,
      "crt_scale": args.crt_scale,
      "fractional_crt_allowance": fractional_allowance,
    },
    "status": result.status,
    "message": result.message,
    "best_source": result.best_source,
    "seed_auxiliaries": result.seed_auxiliaries,
    "trials_completed": result.trials,
    "valid_circuits": result.valid_circuits,
    "seconds": result.elapsed,
  }
  if result.circuit is not None and result.compiled is not None:
    circuit = result.circuit
    compiled = (
      fix_compiled_qubo_variables(
        result.compiled, {circuit.semantic_outputs[0]: 1}
      )
      if args.predicate else result.compiled
    )
    coefficients = (
      (compiled.offset,)
      + compiled.linear
      + tuple(term[2] for term in compiled.quadratic)
    )
    payload.update({
      "circuit_cost": asdict(circuit.cost),
      "total_variables": (
        input_bits
        + (0 if args.predicate else output_bits)
        + compiled.auxiliary_variables
      ),
      "total_auxiliary_upper_bound_with_reserved": (
        compiled.auxiliary_variables + reserved_auxiliaries
      ),
      "auxiliaries_per_crt_bit": (
        (compiled.auxiliary_variables + reserved_auxiliaries)
        / math.log2(args.modulus)
      ),
      "required_crt_scale": (
        None if args.crt_target_bits is None else
        (compiled.auxiliary_variables + reserved_auxiliaries)
        / (
          math.log2(args.crt_target_bits)
          * math.log2(args.modulus)
        )
      ),
      "maximum_absolute_coefficient": max(map(abs, coefficients), default=0),
      "nonzero_linear_terms": sum(
        coefficient != 0 for coefficient in compiled.linear
      ),
      "nonzero_quadratic_terms": len(compiled.quadratic),
      "gates": [
        {
          "output": gate.output,
          "operation": gate.operation,
          "inputs": [asdict(item) for item in gate.inputs],
          "output_inverted": gate.output_inverted,
          "auxiliary_outputs": list(gate.auxiliary_outputs),
        }
        for gate in circuit.gates
      ],
      "output_bindings": [
        asdict(item) for item in circuit.output_bindings
      ],
      "qubo": {
        "variables": list(compiled.variables),
        "semantic_variables": compiled.semantic_variables,
        "auxiliary_variables": compiled.auxiliary_variables,
        "offset": compiled.offset,
        "linear": list(compiled.linear),
        "quadratic": [list(term) for term in compiled.quadratic],
      },
    })
  rendered = json.dumps(payload, indent=2) + "\n"
  print(rendered, end="")
  if args.output is not None:
    path = args.output if args.output.is_absolute() else ROOT / args.output
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(rendered, encoding="utf-8")
    temporary.replace(path)


if __name__ == "__main__":
  main()
