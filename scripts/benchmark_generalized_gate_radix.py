#!/usr/bin/env python3
"""Search catalog-budget generalized-gate DAGs for arbitrary radix maps."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import itertools
import json
from pathlib import Path
import random
import sys
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.generalized_gate_qubo import compile_generalized_gate_qubo
from compiler.generalized_gate_synthesis import (
  synthesize_generalized_gate_circuit,
  truth_columns_from_values,
)
from compiler.generalized_gate_maxsat import (
  synthesize_generalized_gate_circuit_maxsat,
)


def basis(value: str) -> tuple[int, ...]:
  result = tuple(int(part) for part in value.split(",") if part)
  if not result or any(weight <= 0 for weight in result):
    raise argparse.ArgumentTypeError("a radix is a nonempty positive list")
  return result


def residues(modulus: int, radix: tuple[int, ...]) -> tuple[int, ...]:
  return tuple(
    sum(
      weight for index, weight in enumerate(radix)
      if word & (1 << index)
    ) % modulus
    for word in range(1 << len(radix))
  )


def witness_values(
  modulus: int,
  left_basis: tuple[int, ...],
  right_basis: tuple[int, ...],
  *,
  relation: str,
  target: int,
  policy: str,
  seed: int,
) -> tuple[int | None, ...]:
  """Choose one valid right word for every raw left word."""

  left_residues = residues(modulus, left_basis)
  right_residues = residues(modulus, right_basis)
  fibers: dict[int, list[int]] = {}
  for word, residue in enumerate(right_residues):
    fibers.setdefault(residue, []).append(word)
  generator = random.Random(seed)
  linear = tuple(
    generator.randrange(-1000, 1001) for _ in right_basis
  )
  bilinear = tuple(
    tuple(generator.randrange(-1000, 1001) for _ in right_basis)
    for _ in left_basis
  )

  def key(left_word: int, right_word: int):
    right_bits = tuple(
      (right_word >> bit) & 1 for bit in range(len(right_basis))
    )
    if policy == "lexicographic":
      return right_word
    if policy == "reverse_lexicographic":
      return -right_word
    if policy == "minimum_hamming":
      return sum(right_bits), right_word
    if policy == "maximum_hamming":
      return -sum(right_bits), right_word
    if policy == "random_linear":
      return sum(
        weight * bit for weight, bit in zip(linear, right_bits)
      ), right_word
    if policy == "random_bilinear":
      left_bits = tuple(
        (left_word >> bit) & 1 for bit in range(len(left_basis))
      )
      score = sum(
        linear[output] * right_bits[output]
        for output in range(len(right_basis))
      )
      score += sum(
        bilinear[input_bit][output] * left_bits[input_bit]
        * right_bits[output]
        for input_bit in range(len(left_basis))
        for output in range(len(right_basis))
      )
      return score, right_word
    raise ValueError(f"unknown witness policy {policy!r}")

  result = []
  for left_word, left_residue in enumerate(left_residues):
    if relation == "square":
      wanted = (left_residue * left_residue) % modulus
      candidates = fibers.get(wanted, ())
    else:
      candidates = tuple(
        right_word
        for right_word, right_residue in enumerate(right_residues)
        if left_residue * right_residue % modulus == target
      )
    result.append(
      min(candidates, key=lambda word: key(left_word, word))
      if candidates else None
    )
  return tuple(result)


def allowed_values(
  modulus: int,
  left_basis: tuple[int, ...],
  right_basis: tuple[int, ...],
  *,
  relation: str,
  target: int,
) -> tuple[tuple[int, ...], ...]:
  left_residues = residues(modulus, left_basis)
  right_residues = residues(modulus, right_basis)
  result = []
  for left_residue in left_residues:
    if relation == "square":
      wanted = left_residue * left_residue % modulus
      result.append(tuple(
        word for word, residue in enumerate(right_residues)
        if residue == wanted
      ))
    else:
      result.append(tuple(
        word for word, residue in enumerate(right_residues)
        if left_residue * residue % modulus == target
      ))
  return tuple(result)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--left-basis", required=True, type=basis)
  parser.add_argument(
    "--right-basis", required=True, type=basis, action="append"
  )
  parser.add_argument(
    "--relation", choices=("fixed_product", "square"), default="square"
  )
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument(
    "--policies",
    default=(
      "lexicographic,reverse_lexicographic,minimum_hamming,"
      "maximum_hamming,random_linear,random_bilinear"
    ),
  )
  parser.add_argument("--random-trials", type=int, default=4)
  parser.add_argument("--max-gates", type=int, default=10)
  parser.add_argument("--max-fanin", type=int, default=8)
  parser.add_argument(
    "--backend", choices=("beam", "maxsat"), default="maxsat"
  )
  parser.add_argument("--beam-width", type=int, default=512)
  parser.add_argument("--pool-limit", type=int, default=14)
  parser.add_argument("--branch-limit", type=int, default=512)
  parser.add_argument("--max-depth", type=int, default=6)
  parser.add_argument("--signals-per-layer", type=int, default=128)
  parser.add_argument("--candidates-per-signal", type=int, default=6)
  parser.add_argument("--time-limit", type=float, default=60)
  parser.add_argument("--auxiliary-budget", type=int)
  parser.add_argument(
    "--fixed-codebook",
    action="store_true",
    help="disable joint MaxSAT output-codeword selection",
  )
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  policies = tuple(
    policy.strip() for policy in args.policies.split(",") if policy.strip()
  )
  jobs = []
  for right_basis in args.right_basis:
    for policy in policies:
      trials = (
        args.random_trials if policy.startswith("random_") else 1
      )
      jobs.extend(
        (right_basis, policy, trial) for trial in range(trials)
      )

  rows = []
  for job_index, (right_basis, policy, trial) in enumerate(jobs):
    job_seed = args.seed + 1009 * job_index + trial
    values = witness_values(
      args.modulus,
      args.left_basis,
      right_basis,
      relation=args.relation,
      target=args.target % args.modulus,
      policy=policy,
      seed=job_seed,
    )
    allowed = allowed_values(
      args.modulus,
      args.left_basis,
      right_basis,
      relation=args.relation,
      target=args.target % args.modulus,
    )
    care = sum(
      1 << row for row, value in enumerate(values) if value is not None
    )
    packed_values = tuple(0 if value is None else value for value in values)
    started = perf_counter()
    target_columns = truth_columns_from_values(
      packed_values, len(right_basis)
    )
    if args.backend == "beam":
      result = synthesize_generalized_gate_circuit(
        len(args.left_basis),
        target_columns,
        max_gates=args.max_gates,
        max_fanin=args.max_fanin,
        beam_width=args.beam_width,
        pool_limit=args.pool_limit,
        branch_limit=args.branch_limit,
        time_limit=args.time_limit,
        care_mask=care,
        max_auxiliary_cost=args.auxiliary_budget,
        allowed_output_patterns=(
          None if args.fixed_codebook else allowed
        ),
      )
    else:
      result = synthesize_generalized_gate_circuit_maxsat(
        len(args.left_basis),
        target_columns,
        max_depth=args.max_depth,
        max_fanin=args.max_fanin,
        source_pool_limit=args.pool_limit,
        signals_per_layer=args.signals_per_layer,
        candidates_per_signal=args.candidates_per_signal,
        generation_time_limit=args.time_limit,
        care_mask=care,
        max_auxiliary_cost=args.auxiliary_budget,
      )
    row = {
      "modulus": args.modulus,
      "relation": args.relation,
      "target": (
        None if args.relation == "square" else args.target % args.modulus
      ),
      "left_basis": args.left_basis,
      "right_basis": right_basis,
      "policy": policy,
      "trial": trial,
      "seed": job_seed,
      "status": result.status,
      "message": result.message,
      "explored_states": result.explored_states,
      "generated_gates": result.generated_gates,
      "seconds": perf_counter() - started,
    }
    if result.circuit is not None:
      selected_values = []
      for left_word, candidates in enumerate(allowed):
        if not candidates:
          selected_values.append(None)
          continue
        inputs = tuple(
          (left_word >> bit) & 1 for bit in range(len(args.left_basis))
        )
        actual = sum(
          bit << output
          for output, bit in enumerate(result.circuit.evaluate(inputs))
        )
        selected_values.append(actual)
        if actual not in candidates:
          raise AssertionError("generalized radix circuit violates its relation")
      compiled = compile_generalized_gate_qubo(result.circuit)
      coefficients = (
        (compiled.offset,)
        + compiled.linear
        + tuple(term[2] for term in compiled.quadratic)
      )
      row.update({
        "circuit_cost": asdict(result.circuit.cost),
        "total_variables": (
          len(args.left_basis)
          + len(right_basis)
          + compiled.auxiliary_variables
        ),
        "maximum_absolute_coefficient": max(map(abs, coefficients)),
        "nonzero_quadratic_terms": len(compiled.quadratic),
        "selected_output_values": selected_values,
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
    rows.append(row)
    print(json.dumps({
      key: row.get(key) for key in (
        "right_basis", "policy", "trial", "status", "total_variables",
        "maximum_absolute_coefficient", "message", "explored_states",
        "generated_gates", "seconds",
      )
    }), flush=True)

  payload = {
    "format": "cryptoqubo.generalized-gate-radix-benchmark",
    "search": {
      "max_gates": args.max_gates,
      "backend": args.backend,
      "max_fanin": args.max_fanin,
      "beam_width": args.beam_width,
      "pool_limit": args.pool_limit,
      "branch_limit": args.branch_limit,
      "max_depth": args.max_depth,
      "signals_per_layer": args.signals_per_layer,
      "candidates_per_signal": args.candidates_per_signal,
      "time_limit": args.time_limit,
      "auxiliary_budget": args.auxiliary_budget,
    },
    "rows": rows,
  }
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(args.output.suffix + ".tmp")
    temporary.write_text(
      json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )
    temporary.replace(args.output)


if __name__ == "__main__":
  main()
