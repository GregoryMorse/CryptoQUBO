#!/usr/bin/env python3
"""Discover the 2-by-k carry tile from a multiplication truth table.

This is a reproducible driver for the generic ``potential_qubo`` API.  It is
not given the arithmetic carry recurrence or the checked-in direct tile.
"""

from __future__ import annotations

import argparse
import json
from itertools import product
from pathlib import Path
from time import perf_counter

from compiler.atom_qubo import evaluate_qubo
from compiler.potential_qubo import (
  BlockRelationLayout,
  TransitionPotentialCertificate,
  assemble_transition_potential_qubo,
  discover_block_transition_system,
  synthesize_transition_potential,
  verify_transition_potential,
)


def multiplication_relation(first_bits: int, second_bits: int):
  product_bits = first_bits + second_bits

  def relation(*values):
    first = sum(
      int(bit) << shift
      for bit, shift in zip(values[:first_bits], reversed(range(first_bits)))
    )
    second = sum(
      int(bit) << shift
      for bit, shift in zip(values[first_bits:first_bits + second_bits],
                            reversed(range(second_bits)))
    )
    output = sum(
      int(bit) << shift
      for bit, shift in zip(values[first_bits + second_bits:],
                            reversed(range(product_bits)))
    )
    return first * second == output

  return relation


def layout(first_bits: int, second_bits: int) -> BlockRelationLayout:
  input_count = 2 * (first_bits + second_bits)
  output_start = first_bits + second_bits
  return BlockRelationLayout(
    input_count=input_count,
    parameter_indices=tuple(range(first_bits)),
    blocks=tuple(
      ((first_bits + second_bits - 1 - column,),
       (input_count - 1 - column,))
      for column in range(second_bits)
    ),
    terminal_state_indices=tuple(
      output_start + first_bits - 1 - coordinate
      for coordinate in range(first_bits)
    ),
    state_bits=first_bits,
  )


def exhaustive_verify(relation, assembled) -> int:
  checked = 0
  for original in product((0, 1), repeat=assembled.input_count):
    energies = tuple(
      evaluate_qubo(assembled.coefficients, original + auxiliary)
      for auxiliary in product((0, 1), repeat=assembled.auxiliary_count)
    )
    if min(energies) < 0 or ((min(energies) == 0) != relation(*original)):
      raise AssertionError(f"failed at semantic row {original}")
    checked += len(energies)
  return checked


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--first-bits", type=int, default=2)
  parser.add_argument("--source-k", type=int, default=3)
  parser.add_argument("--verify-k", type=int, default=4)
  parser.add_argument("--time-limit", type=float, default=60)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  started = perf_counter()
  source_relation = multiplication_relation(args.first_bits, args.source_k)
  source = discover_block_transition_system(
    source_relation, layout(args.first_bits, args.source_k)
  )
  certificate = synthesize_transition_potential(
    source, time_limit=args.time_limit
  )
  valid, certificate_message = verify_transition_potential(certificate)
  if not valid:
    raise RuntimeError(certificate.message + "; " + certificate_message)

  target_relation = multiplication_relation(args.first_bits, args.verify_k)
  target = discover_block_transition_system(
    target_relation, layout(args.first_bits, args.verify_k)
  )
  if (
    target.transitions != source.transitions
    or target.accepting_states != source.accepting_states
  ):
    raise RuntimeError("the learned transition system did not transfer")
  transferred = TransitionPotentialCertificate(
    target,
    certificate.tile_coefficients,
    certificate.potentials,
    "sat",
    certificate.iterations,
    certificate.path_cuts,
    certificate.elapsed,
    "stationary transfer",
  )
  assembled = assemble_transition_potential_qubo(transferred)
  lifted_rows_checked = exhaustive_verify(target_relation, assembled)
  result = {
    "status": "sat",
    "first_bits": args.first_bits,
    "source_k": args.source_k,
    "verified_k": args.verify_k,
    "transition_count": len(source.transitions),
    "boundary_states": source.boundary_states,
    "accepting_states": source.accepting_states,
    "potential_iterations": certificate.iterations,
    "path_cuts": certificate.path_cuts,
    "discovery_seconds": certificate.elapsed,
    "total_seconds": perf_counter() - started,
    "tile_coefficients": certificate.tile_coefficients,
    "potentials": certificate.potentials,
    "assembled_auxiliaries": assembled.auxiliary_count,
    "lifted_rows_checked": lifted_rows_checked,
    "max_abs_assembled_coefficient": max(map(abs, assembled.coefficients)),
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered)
    print(args.output)


if __name__ == "__main__":
  main()
