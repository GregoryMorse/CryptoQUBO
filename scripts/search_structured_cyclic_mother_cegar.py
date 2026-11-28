#!/usr/bin/env python3
"""CEGAR-search a QUBO inside one cyclic-mother representation family.

The master variables are the half-period bits of the free coordinate
sequences and the shared mother sequence.  Exact radix-representation
equalities remain active throughout.  An infeasible fixed-codebook theory
check returns a Farkas support; the master learns that at least one codeword
in that support must change.  This co-designs the free residue representatives
with the quadratic separator instead of testing an arbitrary MILP witness.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_array, vstack

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  _primitive_integer_coefficients,
  verify_existential_modular_multiplication_qubo,
)
from scripts.search_cyclic_mother_modular_codebook import (
  decode_offset_solution,
  least_primitive_root,
  offset_representation_system,
  offset_tied_coordinate_literal,
  parse_ints,
  semantic_codebook,
  verify_representation,
)
from scripts.search_modular_codebook_cegar import (
  CodebookCegar,
  PersistentGurobiCodebookTheory,
)


def support_variables(
    semantics,
    *,
    prime: int,
    generator: int,
    basis,
    tied_coordinates,
    offsets,
) -> set[int]:
  """Return master bits whose values determine the supported zero rows."""
  logs = {pow(generator, phase, prime): phase for phase in range(prime - 1)}
  half = (prime - 1) // 2
  result = set()
  for left, right in semantics:
    phase = logs[left]
    if pow(generator, (-phase) % (prime - 1), prime) != right:
      raise RuntimeError("semantic pair is not an inverse pair")
    for read_phase in (phase, (-phase) % (prime - 1)):
      for coordinate in range(len(basis)):
        _constant, variable, _sign = offset_tied_coordinate_literal(
          coordinate,
          read_phase,
          tied_coordinates=tied_coordinates,
          offsets=offsets,
          width=len(basis),
          half_period=half,
        )
        result.add(variable)
  return result


def write_checkpoint(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--prime", type=int, default=53)
  parser.add_argument("--basis", default="1,1,1,2,4,8,16,20")
  parser.add_argument("--tied", default="3,4,5")
  parser.add_argument("--offsets", default="0,51,50")
  parser.add_argument("--max-iterations", type=int, default=10000)
  parser.add_argument("--timeout", type=float, default=3600.0)
  parser.add_argument("--theory-timeout", type=float, default=60.0)
  parser.add_argument(
    "--shrink-timeout", type=float, default=30.0,
    help="warm-started deletion time allowed per Gurobi Farkas support",
  )
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--memory-gb", type=float, default=8.0)
  parser.add_argument("--coefficient-bound", type=float, default=1e9)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--scipy-theory", action="store_true")
  parser.add_argument(
    "--output", type=Path,
    default=ROOT / "research_results" / "fixed_modular_qubo"
    / "structured_cyclic_mother_cegar_p53_20260803.json",
  )
  args = parser.parse_args()

  prime = args.prime
  basis = parse_ints(args.basis)
  tied = parse_ints(args.tied)
  offsets = parse_ints(args.offsets)
  if len(tied) != len(offsets):
    raise ValueError("--tied and --offsets must have equal length")
  generator = least_primitive_root(prime)
  representation, rhs = offset_representation_system(
    prime, basis, generator, tied, offsets
  )
  problem = ExistentialModularMultiplicationProblem(
    prime, 1, tuple(basis), tuple(basis)
  )
  codebook_theory = CodebookCegar(problem)
  persistent = None
  if not args.scipy_theory:
    persistent = PersistentGurobiCodebookTheory(
      codebook_theory,
      threads=args.threads,
      soft_memory_limit_gb=args.memory_gb,
      coefficient_bound=args.coefficient_bound,
    )

  payload = {
    "format": "cryptoqubo.structured-cyclic-mother-cegar",
    "prime": prime,
    "basis": basis,
    "generator": generator,
    "tied_coordinates": tied,
    "tied_weights": tuple(basis[index] for index in tied),
    "offsets": offsets,
    "theory": "scipy-unbounded" if persistent is None else "gurobi-bounded",
    "coefficient_bound": None if persistent is None else args.coefficient_bound,
    "iterations": [],
    "status": "running",
  }
  started = time.monotonic()
  rng = np.random.default_rng(args.seed)
  nogoods = []
  lower = list(map(float, rhs))
  upper = list(map(float, rhs))
  try:
    for iteration in range(args.max_iterations):
      elapsed = time.monotonic() - started
      if elapsed >= args.timeout:
        payload["status"] = "timeout"
        break
      matrix = representation
      if nogoods:
        matrix = vstack((representation, *nogoods), format="csr")
      objective = rng.uniform(-1e-5, 1e-5, representation.shape[1])
      master = milp(
        objective,
        integrality=np.ones(representation.shape[1], dtype=np.uint8),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(matrix, lower, upper),
      )
      if master.status == 2:
        payload["status"] = "structured_family_exhausted"
        break
      if master.status != 0 or master.x is None:
        payload["status"] = "master_unknown"
        payload["master_message"] = master.message
        break
      assignment = tuple(int(round(value)) for value in master.x)
      words = decode_offset_solution(
        assignment, prime, basis, tied, offsets
      )
      verify_representation(words, prime, basis, generator)
      codebook = semantic_codebook(words, prime, generator)
      selected = tuple(
        codebook_theory.row_for_lifted[(codebook[semantic], ())]
        for semantic, _rows in codebook_theory.groups
      )
      remaining = min(
        args.theory_timeout,
        max(0.01, args.timeout - (time.monotonic() - started)),
      )
      if persistent is None:
        primal = codebook_theory.primal(selected)
        if primal.status == 0:
          theory_status, theory_result = "sat", tuple(primal.x)
        elif primal.status == 2:
          support = codebook_theory.farkas_support(selected)
          theory_status = "unsat"
          theory_result = tuple(range(len(selected))) if support is None else support
        else:
          theory_status, theory_result = "timeout", ()
      else:
        theory_status, theory_result = persistent.check(selected, remaining)

      record = {
        "iteration": iteration + 1,
        "theory_status": theory_status,
        "elapsed_seconds": time.monotonic() - started,
      }
      if theory_status == "sat":
        reduced = _primitive_integer_coefficients(theory_result)
        coefficients = tuple(
          int(round(value))
          for value in codebook_theory.expand_coefficients(reduced)
        )
        verified, message, witnesses = (
          verify_existential_modular_multiplication_qubo(
            problem, coefficients, 0
          )
        )
        record.update({
          "exact_integer_verified": verified,
          "verify_message": message,
          "max_abs_coefficient": max(map(abs, coefficients)),
          "nonzero_coefficients": sum(value != 0 for value in coefficients),
        })
        if verified:
          record["coefficients"] = coefficients
          record["codewords_by_exponent"] = words
          record["zero_witnesses"] = witnesses
          payload["status"] = "sat"
        else:
          payload["status"] = "floating_sat_not_exactified"
        payload["iterations"].append(record)
        break
      if theory_status in {"timeout", "numerical"}:
        record["message"] = "theory oracle did not decide the codebook"
        payload["iterations"].append(record)
        payload["status"] = "theory_" + theory_status
        break

      support = tuple(map(int, theory_result))
      original_support_size = len(support)
      if persistent is not None and support and args.shrink_timeout > 0:
        support = persistent.shrink_support(
          selected, support, args.shrink_timeout
        )
      semantics = tuple(codebook_theory.groups[group][0] for group in support)
      variables = support_variables(
        semantics,
        prime=prime,
        generator=generator,
        basis=basis,
        tied_coordinates=tied,
        offsets=offsets,
      )
      if not variables:
        variables = set(range(len(assignment)))
      row = np.zeros((1, len(assignment)), dtype=np.int8)
      ones = 0
      for variable in variables:
        if assignment[variable]:
          row[0, variable] = -1
          ones += 1
        else:
          row[0, variable] = 1
      nogoods.append(csr_array(row))
      lower.append(float(1 - ones))
      upper.append(np.inf)
      record.update({
        "original_farkas_support_size": original_support_size,
        "farkas_support_size": len(support),
        "nogood_master_variables": len(variables),
      })
      payload["iterations"].append(record)
      payload["completed_iterations"] = iteration + 1
      write_checkpoint(args.output, payload)
      print(
        f"iteration={iteration + 1} unsat support={len(support)} "
        f"master_bits={len(variables)} elapsed={record['elapsed_seconds']:.1f}s",
        flush=True,
      )
    else:
      payload["status"] = "iteration_limit"
  finally:
    if persistent is not None:
      persistent.delete()
  payload["completed_iterations"] = len(payload["iterations"])
  payload["elapsed_seconds"] = time.monotonic() - started
  write_checkpoint(args.output, payload)
  print(json.dumps({
    "status": payload["status"],
    "iterations": payload["completed_iterations"],
    "elapsed_seconds": payload["elapsed_seconds"],
  }, indent=2))


if __name__ == "__main__":
  main()
