#!/usr/bin/env python3
"""Exact-test codebooks transferred under radix-coordinate permutations."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  qubo_energy,
  verify_existential_modular_multiplication_qubo,
)
from scripts.transfer_modular_codebook import (
  gurobi_separated_fixed_codebook_lp,
  primitive_integer_coefficients,
)


def parse_basis(text: str) -> tuple[int, ...]:
  result = tuple(int(value) for value in text.split(",") if value)
  if not result:
    raise argparse.ArgumentTypeError("basis cannot be empty")
  return result


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--left-basis", type=parse_basis, required=True)
  parser.add_argument("--right-basis", type=parse_basis)
  parser.add_argument("--source-modulus", type=int, required=True)
  parser.add_argument("--source-target", type=int, default=1)
  parser.add_argument("--permute-prefix", type=int, default=3)
  parser.add_argument("--timeout-per-alignment", type=float, default=15.0)
  parser.add_argument("--max-alignments", type=int)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  right_basis = args.right_basis or args.left_basis
  problem = ExistentialModularMultiplicationProblem(
    args.modulus, args.target, args.left_basis, right_basis
  )
  cache = load_modular_cache()
  source = cache[
    (
      args.source_modulus,
      args.source_target % args.source_modulus,
      False,
    )
  ]
  left_width, right_width = int(source[0]), int(source[1])
  if left_width != len(args.left_basis) or right_width != len(right_basis):
    raise ValueError("source and target operand widths must agree")
  if source[7]:
    raise ValueError("source must have zero auxiliaries")
  prefix = args.permute_prefix
  if prefix < 0 or prefix > min(left_width, right_width):
    raise ValueError("invalid permutation prefix")
  coefficient = tuple(source[6])
  prefix_permutations = tuple(itertools.permutations(range(prefix)))
  suffix_left = tuple(range(prefix, left_width))
  suffix_right = tuple(range(prefix, right_width))
  records = []
  alignment_number = 0
  result_payload = None
  for left_prefix in prefix_permutations:
    left_permutation = left_prefix + suffix_left
    for right_prefix in prefix_permutations:
      if (
          args.max_alignments is not None
          and alignment_number >= args.max_alignments
      ):
        break
      right_permutation = right_prefix + suffix_right
      codebook = {}
      for semantic, rows in problem.semantic_groups().items():
        def source_row(row):
          left = row[:left_width]
          right = row[left_width:]
          return (
            tuple(left[index] for index in left_permutation)
            + tuple(right[index] for index in right_permutation)
          )

        codebook[semantic] = min(rows, key=lambda row: (
          qubo_energy(coefficient, source_row(row), ()),
          sum(row),
          row,
        ))
      raw, status = gurobi_separated_fixed_codebook_lp(
        problem,
        codebook,
        timeout=args.timeout_per_alignment,
      )
      record = {
        "alignment": alignment_number,
        "left_permutation": list(left_permutation),
        "right_permutation": list(right_permutation),
        "status": status,
      }
      records.append(record)
      print(json.dumps(record), flush=True)
      if raw:
        candidate = primitive_integer_coefficients(raw)
        verified, message, witnesses = (
          verify_existential_modular_multiplication_qubo(
            problem, candidate, 0
          )
        )
        if verified:
          result_payload = {
            "search": "permuted-catalog-codebook-transfer",
            "source_modulus": args.source_modulus,
            "source_target": args.source_target,
            "alignment": alignment_number,
            "left_permutation": list(left_permutation),
            "right_permutation": list(right_permutation),
            "modulus": problem.modulus,
            "target": problem.target,
            "left_basis": list(problem.left_basis),
            "right_basis": list(problem.right_basis),
            "original_bits": problem.n,
            "auxiliary_bits": 0,
            "status": "sat",
            "message": message,
            "coefficients": list(candidate),
            "zero_witnesses": list(witnesses),
          }
          break
      alignment_number += 1
    if result_payload is not None or (
        args.max_alignments is not None
        and alignment_number >= args.max_alignments
    ):
      break

  payload = result_payload or {
    "search": "permuted-catalog-codebook-transfer",
    "source_modulus": args.source_modulus,
    "source_target": args.source_target,
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "original_bits": problem.n,
    "auxiliary_bits": 0,
    "status": "exhausted",
    "message": "no tested coordinate alignment produced a certificate",
    "coefficients": [],
    "zero_witnesses": [],
  }
  payload["alignments_tested"] = len(records)
  payload["records"] = records
  serialized = json.dumps(payload, indent=2) + "\n"
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(serialized, encoding="utf-8")
    print(json.dumps({
      "status": payload["status"],
      "alignments_tested": len(records),
      "output": str(args.output),
    }))
  else:
    print(serialized, end="")


if __name__ == "__main__":
  main()
