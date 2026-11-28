#!/usr/bin/env python3
"""Exactify a certificate-projected codebook at integer coefficient bounds.

The input certificate supplies both a feasible radix pair and a zero witness
in every semantic fiber.  Holding one such witness per fiber converts the
existential leaf problem into an ordinary bounded integer separator.  This is
deliberately a cheap coefficient/codebook refit, not a claim of global
infeasibility when a chosen codebook fails.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  verify_existential_modular_multiplication_qubo,
)
from scripts.search_alternating_full_modular_qubo import (
  certificate_initial_codebook,
  flat_to_modular_coefficients,
  load_initial_certificate,
  parse_basis,
  truth_table,
)
from scripts.search_fixed_radix_transversal_benders import solve_separator_oracle


def parse_bounds(value: str) -> tuple[int, ...]:
  bounds = tuple(sorted(set(int(part) for part in value.split(",") if part)))
  if not bounds or bounds[0] <= 0:
    raise argparse.ArgumentTypeError("bounds must be positive integers")
  return bounds


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificate", type=Path)
  parser.add_argument("--modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--left-basis", type=parse_basis)
  parser.add_argument("--right-basis", type=parse_basis)
  parser.add_argument("--auxiliary-bits", type=int, default=0)
  parser.add_argument("--bounds", type=parse_bounds, default=(32, 64, 128))
  parser.add_argument("--timeout", type=float, default=120.0,
                      help="seconds per coefficient bound")
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--seed", type=int, default=20260814)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  source = load_initial_certificate(args.certificate)
  source_auxiliary = int(source.get(
    "auxiliary_count", source.get("auxiliary_bits", 0)
  ))
  if source_auxiliary > args.auxiliary_bits:
    raise ValueError("target must retain every source auxiliary coordinate")
  override = any((args.modulus, args.left_basis, args.right_basis))
  if override and not all((args.modulus, args.left_basis, args.right_basis)):
    raise ValueError("target modulus and both target bases must be supplied")
  problem = ExistentialModularMultiplicationProblem(
    int(args.modulus if override else source["modulus"]),
    int(args.target if override else source.get("target", 1)),
    tuple(args.left_basis if override else map(int, source["left_basis"])),
    tuple(args.right_basis if override else map(int, source["right_basis"])),
  )
  bits, features, margins, _semantics, groups = truth_table(
    problem, args.auxiliary_bits,
  )
  valid_rows = np.flatnonzero(margins == 0)
  selected = certificate_initial_codebook(problem, bits, groups, source)
  if selected is None:
    raise ValueError("source certificate cannot initialize the target codebook")

  started = time.monotonic()
  attempts = []
  exact = None
  witnesses = []
  for index, bound in enumerate(args.bounds):
    result = solve_separator_oracle(
      features, valid_rows, groups, selected,
      coefficient_bound=bound, timeout=args.timeout,
      threads=args.threads, seed=args.seed + index,
    )
    attempts.append({"coefficient_bound": bound, **result})
    if result["status"] != "sat":
      continue
    exact = flat_to_modular_coefficients(
      result["coefficients"], problem.n, args.auxiliary_bits,
    )
    verified, message, witnesses = (
      verify_existential_modular_multiplication_qubo(
        problem, exact, args.auxiliary_bits,
      )
    )
    if not verified:
      raise AssertionError(message)
    break

  payload = {
    "method": "fixed-zero-codebook-bounded-integer-exactification",
    "status": "sat" if exact is not None else "unknown",
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "auxiliary_bits": args.auxiliary_bits,
    "selected_rows": list(selected),
    "bounds": list(args.bounds),
    "attempts": attempts,
    "coefficients": list(exact) if exact is not None else [],
    "zero_witnesses": witnesses,
    "elapsed_seconds": time.monotonic() - started,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "status": payload["status"], "attempts": [
      {"bound": row["coefficient_bound"], "status": row["status"],
       "seconds": row["elapsed_seconds"]} for row in attempts
    ], "output": str(args.output),
  }, indent=2))


if __name__ == "__main__":
  main()
