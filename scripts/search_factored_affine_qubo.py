#!/usr/bin/env python3
"""Expose a factored affine inverse radix by an ideal quadratic function.

The affine histogram factorizer supplies a CRT-compatible expanded radix and
a small structured set of possible witnesses.  Exact two-cycle and subcube
trades are compiled first.  A finite-domain master chooses one representative
per inverse residue pair; coefficient infeasibility is then converted to an
exact rational Farkas certificate and a reusable representative nogood.

No integer coefficient or basis variables occur in this search.  SciPy is
used only to discover a Farkas support or a real coefficient vector; every
learned conflict is reconstructed and verified over the rationals.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
from pathlib import Path
import time

from sat_qubo.modular_qubo import (
  ModularFarkasCertificate,
  direct_codebook_modular_multiplication_qubo,
  exact_modular_qubo_farkas_certificate,
  find_factored_affine_inverse_codebook,
  verify_existential_modular_multiplication_qubo,
)
from scripts.search_modular_codebook_cegar import CodebookCegar


def _fraction(value: Fraction) -> list[int]:
  return [value.numerator, value.denominator]


def _certificate_payload(
    certificate: ModularFarkasCertificate,
) -> dict[str, object]:
  def rows(values):
    return [
      {
        "original": list(original),
        "auxiliary": list(auxiliary),
        "weight": _fraction(weight),
      }
      for original, auxiliary, weight in values
    ]

  return {
    "lower_rows": rows(certificate.lower_rows),
    "zero_rows": rows(certificate.zero_rows),
    "contradiction": _fraction(certificate.contradiction),
  }


def _save(path: Path, payload: dict[str, object]) -> None:
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(
    json.dumps(payload, indent=2, sort_keys=True) + "\n",
    encoding="utf-8",
  )
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--iterations", type=int, default=20)
  parser.add_argument("--timeout", type=float)
  parser.add_argument("--checkpoint", type=Path)
  parser.add_argument("--seed", type=int)
  args = parser.parse_args()
  if args.iterations < 1:
    raise ValueError("iterations must be positive")

  codebook = find_factored_affine_inverse_codebook(args.modulus)
  if codebook is None:
    raise ValueError(
      "no bounded-left/factored-right affine inverse codebook exists"
    )
  problem = codebook.lifted_problem()
  seed = args.modulus if args.seed is None else args.seed
  learned_clauses: list[tuple[int, ...]] = []
  certificates: list[dict[str, object]] = []
  completed = 0
  if args.checkpoint is not None and args.checkpoint.exists():
    saved = json.loads(args.checkpoint.read_text(encoding="utf-8"))
    expected = {
      "modulus": args.modulus,
      "left_basis": list(problem.left_basis),
      "right_basis": list(problem.right_basis),
    }
    if any(saved.get(key) != value for key, value in expected.items()):
      raise ValueError("checkpoint does not match the generated affine radix")
    learned_clauses = [
      tuple(int(row) for row in clause)
      for clause in saved.get("learned_clauses", ())
    ]
    certificates = list(saved.get("certificates", ()))
    completed = int(saved.get("iterations", 0))

  solver = CodebookCegar(
    problem,
    learned_clauses,
    candidate_groups=codebook.lifted_candidate_groups(),
    seed=seed,
  )
  solver.add_all_disjoint_two_cycle_clauses()
  solver.add_all_disjoint_subcube_clauses()
  # Precompiled clauses are reproducible from the radix; store only the exact
  # Farkas clauses that were learned dynamically.
  precompiled_count = len(solver.clauses) - len(learned_clauses)
  deadline = None if args.timeout is None else time.monotonic() + args.timeout
  status = "unknown"
  coefficients: tuple[int | float, ...] = ()

  def payload() -> dict[str, object]:
    return {
      "search": "factored-affine-quadratic-exposure",
      "modulus": args.modulus,
      "target": 1,
      "left_basis": list(problem.left_basis),
      "right_basis": list(problem.right_basis),
      "width_per_operand": len(problem.left_basis),
      "candidate_rows": len(solver.valid_rows),
      "precompiled_clauses": precompiled_count,
      "iterations": completed,
      "status": status,
      "learned_clauses": [list(clause) for clause in learned_clauses],
      "certificates": certificates,
      "coefficients": list(coefficients),
    }

  for _offset in range(args.iterations):
    remaining = None if deadline is None else deadline - time.monotonic()
    if remaining is not None and remaining <= 0:
      status = "timeout"
      break
    try:
      selected = solver.solve_master_csp(completed, remaining)
    except TimeoutError:
      status = "timeout"
      break
    if selected is None:
      status = "unsat"
      break

    support = solver.farkas_support(selected)
    if support is None:
      primal = solver.primal(selected)
      if primal.status != 0:
        raise RuntimeError(primal.message)
      real_coefficients = tuple(float(value) for value in primal.x)
      verified, message, _witnesses = (
        verify_existential_modular_multiplication_qubo(
          problem, real_coefficients, 0, tolerance=1e-6
        )
      )
      if not verified:
        raise RuntimeError(message)
      semantic_codebook = {
        solver.groups[group][0]: solver.lifted[row][0]
        for group, row in enumerate(selected)
      }
      exact = direct_codebook_modular_multiplication_qubo(
        problem, semantic_codebook
      )
      coefficients = (
        exact.coefficients if exact.status == "sat" else real_coefficients
      )
      status = "sat"
      completed += 1
      break

    proposed_zeros = tuple(
      (solver.lifted[selected[group]][0], ()) for group in support
    )
    certificate = exact_modular_qubo_farkas_certificate(
      problem, proposed_zeros
    )
    if certificate is None:
      raise RuntimeError("could not reconstruct the Farkas conflict exactly")
    clause = tuple(sorted({
      solver.row_for_lifted[(original, auxiliary)]
      for original, auxiliary, _weight in certificate.zero_rows
      if len(solver.rows_by_group[
        solver.group_for_row[
          solver.row_for_lifted[(original, auxiliary)]
        ]
      ]) > 1
    }))
    learned_clauses.append(clause)
    solver.clauses.append(clause)
    certificates.append(_certificate_payload(certificate))
    completed += 1
    print(json.dumps({
      "iteration": completed,
      "support": len(support),
      "exact_zero_rows": len(certificate.zero_rows),
      "exact_lower_rows": len(certificate.lower_rows),
      "clause": len(clause),
      "contradiction": str(certificate.contradiction),
    }), flush=True)
    if not clause:
      status = "unsat"
      break
    if args.checkpoint is not None:
      _save(args.checkpoint, payload())

  if args.checkpoint is not None:
    _save(args.checkpoint, payload())
  print(json.dumps({
    "status": status,
    "iterations": completed,
    "precompiled_clauses": precompiled_count,
    "learned_clauses": len(learned_clauses),
    "certificates": len(certificates),
    "coefficients": list(coefficients),
  }), flush=True)


if __name__ == "__main__":
  main()
