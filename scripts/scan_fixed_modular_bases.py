#!/usr/bin/env python3
"""Scan covering residue bases for compact modular multiplication QUBOs."""

from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  covering_residue_bases,
  synthesize_existential_modular_multiplication_qubo_scipy,
  synthesize_existential_modular_multiplication_qubo,
  synthesize_normalized_existential_modular_multiplication_qubo,
  verify_existential_modular_multiplication_qubo,
)
from scripts.search_complement_modular_qubo import (
  ComplementInvariantCegar,
  _integerize,
)
from scripts.rank_complement_radices import (
  rank_symmetric_complement_radices,
)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--width", type=int)
  parser.add_argument("--wrap", action="store_true")
  parser.add_argument("--maximum-auxiliary-bits", type=int, default=0)
  parser.add_argument("--coefficient-bound", type=int, default=256)
  parser.add_argument("--timeout-per-instance", type=float, default=30)
  parser.add_argument("--max-bases", type=int)
  parser.add_argument("--max-pairs", type=int)
  parser.add_argument("--stop-after-feasible", action="store_true")
  parser.add_argument(
    "--discovery-first",
    action="store_true",
    help=(
      "search zero-auxiliary complement-invariant encodings with the "
      "coefficient-bound-free normalized MILP"
    ),
  )
  parser.add_argument(
    "--lp-backend",
    choices=("auto", "gurobi", "scipy"),
    default="auto",
  )
  parser.add_argument(
    "--symmetric-only",
    action="store_true",
    help="test only equal left/right radices",
  )
  parser.add_argument(
    "--rank-limit",
    type=int,
    default=64,
    help=(
      "retain this many best complement radices before pair search; "
      "use 0 for unranked exhaustive enumeration"
    ),
  )
  parser.add_argument(
    "--maximum-sum-multiple",
    type=int,
    default=1,
    help="largest multiple of the modulus allowed as a complement radix sum",
  )
  parser.add_argument(
    "--lp-filter-timeout",
    type=float,
    default=0,
    help=(
      "seconds per radix pair for the sound normalized LP relaxation; "
      "0 disables the prefilter"
    ),
  )
  parser.add_argument("--output")
  args = parser.parse_args()

  if args.rank_limit < 0:
    parser.error("--rank-limit cannot be negative")
  if args.maximum_sum_multiple < 1:
    parser.error("--maximum-sum-multiple must be positive")
  if args.lp_filter_timeout < 0:
    parser.error("--lp-filter-timeout cannot be negative")

  if args.discovery_first and args.rank_limit:
    width = (
      args.width
      if args.width is not None
      else math.ceil(math.log2(args.modulus))
    )
    bases = [
      basis for _score, basis in rank_symmetric_complement_radices(
        args.modulus,
        width,
        args.rank_limit,
        target=args.target,
        maximum_sum_multiple=args.maximum_sum_multiple,
      )
    ]
  else:
    bases = list(covering_residue_bases(
      args.modulus, args.width, wrap=args.wrap
    ))
  if args.discovery_first and not args.rank_limit:
    # Simultaneous complement maps every residue to its negative whenever the
    # radix sum is zero modulo n.  This exact algebraic filter removes nearly
    # all bases before any MILP is built and imposes no coefficient bound.
    bases = [
      basis for basis in bases if sum(basis) % args.modulus == 0
    ]
  if args.max_bases is not None:
    bases = bases[:args.max_bases]
  records = []
  pairs = (
    ((basis, basis) for basis in bases)
    if args.symmetric_only
    else itertools.combinations_with_replacement(bases, 2)
  )
  for pair_index, (left_basis, right_basis) in enumerate(pairs):
    if args.max_pairs is not None and pair_index >= args.max_pairs:
      break
    attempts = []
    result = None
    selected_options = ()
    if args.discovery_first:
      solver = ComplementInvariantCegar(
        args.modulus,
        left_basis,
        right_basis,
        target=args.target,
      )
      lp_filter = "disabled"
      if args.lp_filter_timeout:
        passed, relaxation = solver.normalized_joint_lp_filter(
          args.lp_filter_timeout
        )
        lp_filter = (
          "passed" if passed is True
          else "timeout" if passed is None
          else "pruned"
        )
      if lp_filter == "pruned":
        selected, decision, status = None, relaxation, "lp-pruned"
      else:
        try:
          selected, decision = solver.normalized_joint_milp(
            args.timeout_per_instance, backend=args.lp_backend
          )
        except TimeoutError:
          selected, decision = None, None
          status = "timeout"
        else:
          status = (
            "sat" if selected is not None
            else "timeout" if decision.status == 1 else "unsat"
          )
      attempts.append({
        "auxiliary_bits": 0,
        "status": status,
        "coefficient_bound": None,
        "lp_filter": lp_filter,
      })
      if selected is not None:
        selected_options = tuple(selected)
        fixed = synthesize_existential_modular_multiplication_qubo_scipy(
          solver.problem,
          coefficient_bound=None,
          fixed_codebook=solver.complete_codebook(selected),
        )
        if fixed.status != "sat":
          raise RuntimeError(
            "normalized discovery found a codebook but exact coefficient "
            f"recovery failed: {fixed.message}"
          )
        coefficients = _integerize(fixed.coefficients)
        verified, message, witnesses = (
          verify_existential_modular_multiplication_qubo(
            solver.problem, coefficients, 0
          )
        )
        if not verified:
          raise RuntimeError(message)
        result = fixed.__class__(
          n=fixed.n,
          nsubs=0,
          coefficients=coefficients,
          status="sat",
          message=message,
          zero_witnesses=witnesses,
        )
      elif args.maximum_auxiliary_bits:
        # The complement quotient is strongest at zero auxiliaries.  For one
        # or more auxiliary bits, use the general full-spin normalization in
        # increasing width order.  The first certificate is therefore
        # lexicographically minimal in auxiliary count, still without any
        # arbitrary coefficient bound.
        for auxiliary_bits in range(1, args.maximum_auxiliary_bits + 1):
          normalized = (
            synthesize_normalized_existential_modular_multiplication_qubo(
              solver.problem,
              auxiliary_bits,
              timeout=args.timeout_per_instance,
              verbose=False,
            )
          )
          attempts.append({
            "auxiliary_bits": auxiliary_bits,
            "status": normalized.status,
            "coefficient_bound": None,
            "lp_filter": "not-applicable",
          })
          if (
              normalized.coefficients
              and normalized.status != "numerical_failure"
          ):
            result = normalized
            break
    else:
      problem = ExistentialModularMultiplicationProblem(
        args.modulus, args.target, left_basis, right_basis
      )
      for auxiliary_bits in range(args.maximum_auxiliary_bits + 1):
        result = synthesize_existential_modular_multiplication_qubo(
          problem,
          auxiliary_bits,
          coefficient_bound=args.coefficient_bound,
          timeout=args.timeout_per_instance,
        )
        attempts.append({
          "auxiliary_bits": auxiliary_bits,
          "status": result.status,
          "coefficient_bound": args.coefficient_bound,
        })
        if result.coefficients:
          break
    record = {
      "left_basis": left_basis,
      "right_basis": right_basis,
      "attempts": attempts,
      "selected_options": selected_options,
      "auxiliary_bits": (
        result.nsubs
        if result is not None and result.coefficients else None
      ),
      "coefficients": (
        result.coefficients
        if result is not None and result.coefficients else ()
      ),
    }
    records.append(record)
    print(json.dumps(record))
    if args.stop_after_feasible and result is not None and result.coefficients:
      break

  payload = {
    "modulus": args.modulus,
    "target": args.target % args.modulus,
    "wrap": args.wrap,
    "basis_count": len(bases),
    "records": records,
  }
  if args.output:
    with open(args.output, "w", encoding="utf-8") as output:
      json.dump(payload, output, indent=2)
      output.write("\n")


if __name__ == "__main__":
  main()
