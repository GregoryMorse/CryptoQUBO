#!/usr/bin/env python3
"""Exact CEGAR witness selection for one modular-square radix pair."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularSquareProblem,
  verify_existential_modular_multiplication_qubo,
)
from scripts.scan_modular_square_bases import parse_basis
from scripts.search_complement_modular_qubo import _integerize
from scripts.search_modular_codebook_cegar import (
  CodebookCegar,
  IncrementalSatCodebookMaster,
  PersistentGurobiCodebookTheory,
)


def save(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--input-basis", type=parse_basis, required=True)
  parser.add_argument("--output-basis", type=parse_basis, required=True)
  parser.add_argument("--auxiliary-bits", type=int, default=0)
  parser.add_argument(
    "--semantic-inputs",
    help=(
      "comma-separated input residues whose square fibers must attain zero; "
      "omitted valid fibers remain globally nonnegative and may close "
      "automatically"
    ),
  )
  parser.add_argument("--iterations", type=int, default=1000)
  parser.add_argument("--timeout", type=float)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--sat-backend", default="cadical195")
  parser.add_argument(
    "--theory-backend", choices=("scipy", "gurobi"), default="scipy"
  )
  parser.add_argument("--threads", type=int, default=2)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=2.0)
  parser.add_argument(
    "--max-output-exceptions",
    type=int,
    help=(
      "factor the square codebook through one preferred raw output per "
      "quadratic residue, allowing at most this many root exceptions"
    ),
  )
  parser.add_argument(
    "--max-non-gray-transitions",
    type=int,
    help=(
      "require consecutive input residues to use one-bit-adjacent raw "
      "representatives except for at most this many cyclic transitions"
    ),
  )
  parser.add_argument(
    "--max-input-carry-cost",
    type=int,
    help=(
      "bound the non-cyclic consecutive-residue input walk by its exact "
      "total Hamming carry cost"
    ),
  )
  parser.add_argument("--no-shrink-farkas", action="store_true")
  parser.add_argument(
    "--shrink-farkas-every",
    type=int,
    default=1,
    metavar="N",
    help=(
      "deletion-shrink every Nth Farkas clause and learn full supports "
      "between them"
    ),
  )
  parser.add_argument("--checkpoint", type=Path, required=True)
  parser.add_argument(
    "--clause-source",
    type=Path,
    action="append",
    default=[],
    help=(
      "checkpoint whose compatible learned clauses are imported when every "
      "named row belongs to this semantic core; may be repeated"
    ),
  )
  parser.add_argument(
    "--witness-source",
    type=Path,
    action="append",
    default=[],
    help=(
      "compatible core checkpoint whose zero witnesses seed SAT phases; "
      "may be repeated"
    ),
  )
  parser.add_argument("--checkpoint-every", type=int, default=10)
  args = parser.parse_args()
  if args.auxiliary_bits < 0:
    parser.error("auxiliary bits cannot be negative")
  if args.shrink_farkas_every < 1:
    parser.error("Farkas shrink interval must be positive")

  problem = ExistentialModularSquareProblem(
    args.modulus, args.input_basis, args.output_basis
  )
  if args.semantic_inputs:
    active_inputs = tuple(sorted({
      int(value) % args.modulus
      for value in args.semantic_inputs.split(",") if value
    }))
    if not active_inputs:
      parser.error("--semantic-inputs must contain at least one residue")
  else:
    active_inputs = tuple(range(args.modulus))
  active_semantics = tuple(
    (operand, operand * operand % args.modulus)
    for operand in active_inputs
  )
  partial_core = len(active_inputs) < args.modulus
  if partial_core and (
      args.max_non_gray_transitions is not None
      or args.max_input_carry_cost is not None
  ):
    parser.error(
      "input-transition factoring requires all semantic input residues"
    )
  payload = {
    "relation": "square",
    "modulus": args.modulus,
    "input_basis": list(args.input_basis),
    "output_basis": list(args.output_basis),
    "auxiliary_bits": args.auxiliary_bits,
    "active_inputs": list(active_inputs),
    "iterations": 0,
    "status": "unknown",
    "clauses": [],
    "coefficients": [],
    "records": [],
  }
  if args.checkpoint.exists():
    saved = json.loads(args.checkpoint.read_text(encoding="utf-8"))
    identity = (
      saved.get("relation"),
      saved.get("modulus"),
      tuple(saved.get("input_basis", ())),
      tuple(saved.get("output_basis", ())),
      int(saved.get("auxiliary_bits", 0)),
      tuple(saved.get("active_inputs", range(args.modulus))),
    )
    expected = (
      "square", args.modulus, args.input_basis, args.output_basis,
      args.auxiliary_bits, active_inputs,
    )
    if identity != expected:
      raise ValueError("checkpoint does not match the requested square")
    payload = saved

  preferred_lifted = {}
  for source_path in args.witness_source:
    source = json.loads(source_path.read_text(encoding="utf-8"))
    source_identity = (
      source.get("relation"),
      source.get("modulus"),
      tuple(source.get("input_basis", ())),
      tuple(source.get("output_basis", ())),
      int(source.get("auxiliary_bits", 0)),
    )
    expected_source = (
      "square", args.modulus, args.input_basis, args.output_basis,
      args.auxiliary_bits,
    )
    if source_identity != expected_source:
      raise ValueError(f"incompatible witness source {source_path}")
    for witness in source.get("zero_witnesses", ()):
      semantic = tuple(map(int, witness["semantic"]))
      if semantic in active_semantics:
        preferred_lifted[semantic] = (
          tuple(map(int, witness["original"])),
          tuple(map(int, witness["auxiliary"])),
        )

  solver = CodebookCegar(
    problem,
    [tuple(clause) for clause in payload.get("clauses", ())],
    auxiliary_bits=args.auxiliary_bits,
    seed=args.seed,
    active_semantics=active_semantics,
    preferred_lifted_codebook=preferred_lifted,
  )
  imported_clauses = 0
  if not args.checkpoint.exists():
    existing = set(solver.clauses)
    for source_path in args.clause_source:
      source = json.loads(source_path.read_text(encoding="utf-8"))
      source_identity = (
        source.get("relation"),
        source.get("modulus"),
        tuple(source.get("input_basis", ())),
        tuple(source.get("output_basis", ())),
        int(source.get("auxiliary_bits", 0)),
      )
      expected_source = (
        "square", args.modulus, args.input_basis, args.output_basis,
        args.auxiliary_bits,
      )
      if source_identity != expected_source:
        raise ValueError(f"incompatible clause source {source_path}")
      for raw_clause in source.get("clauses", ()):
        clause = tuple(map(int, raw_clause))
        if (
            clause
            and clause not in existing
            and all(row in solver.selector_for_row for row in clause)
        ):
          solver.clauses.append(clause)
          existing.add(clause)
          imported_clauses += 1
    payload["clause_sources"] = [str(path) for path in args.clause_source]
    payload["imported_clauses"] = imported_clauses
    payload["witness_sources"] = [str(path) for path in args.witness_source]
    payload["preferred_witnesses"] = len(preferred_lifted)
  master = IncrementalSatCodebookMaster(
    solver, solver.clauses, backend=args.sat_backend
  )
  if args.max_output_exceptions is not None:
    master.add_square_output_factoring(
      len(problem.input_basis), args.max_output_exceptions
    )
  if args.max_non_gray_transitions is not None:
    master.add_square_input_gray_factoring(
      len(problem.input_basis), args.max_non_gray_transitions
    )
  if args.max_input_carry_cost is not None:
    minimum_carry_cost = master.add_square_input_carry_factoring(
      len(problem.input_basis), args.max_input_carry_cost
    )
    payload["input_carry_cost"] = {
      "minimum": minimum_carry_cost,
      "maximum": args.max_input_carry_cost,
      "cyclic": False,
    }
  theory = (
    PersistentGurobiCodebookTheory(
      solver,
      threads=args.threads,
      soft_memory_limit_gb=args.soft_memory_limit_gb,
    )
    if args.theory_backend == "gurobi" else None
  )
  completed = int(payload.get("iterations", 0))
  last_completed = completed
  deadline = None if args.timeout is None else time.monotonic() + args.timeout
  status = "unknown"
  coefficients = ()

  for offset in range(args.iterations):
    remaining = None if deadline is None else deadline - time.monotonic()
    if remaining is not None and remaining <= 0:
      status = "timeout"
      break
    try:
      selected = master.solve()
    except TimeoutError:
      status = "timeout"
      break
    if selected is None:
      status = "core_unsat" if partial_core else "unsat"
      completed += offset
      break
    if theory is None:
      support = solver.farkas_support(selected)
      theory_coefficients = None
    else:
      theory_status, theory_result = theory.check(selected, remaining)
      if theory_status == "timeout":
        status = "timeout"
        break
      if theory_status == "numerical":
        support = solver.farkas_support(selected)
        theory_coefficients = None
      elif theory_status == "sat":
        support = None
        theory_coefficients = theory_result
      else:
        support = tuple(theory_result)
        theory_coefficients = None
        # Never trust a floating dual support as a logical clause until the
        # ordinary exact-rational recovery path confirms infeasibility.
        trial = tuple(selected[group] for group in support)
        if not support or solver.primal(trial).status != 2:
          support = solver.farkas_support(selected)
    if support is None:
      primal = solver.primal(selected)
      if primal.status != 0:
        raise RuntimeError(primal.message)
      coefficients = _integerize(primal.x)
      verified, message, closure = solver.verify_active_qubo(coefficients)
      if not verified:
        raise RuntimeError(message)
      if len(closure) == args.modulus:
        verified, message, _witnesses = (
          verify_existential_modular_multiplication_qubo(
            problem, coefficients, args.auxiliary_bits
          )
        )
        if not verified:
          raise RuntimeError(message)
        status = "sat"
      else:
        status = "core_sat"
      payload["closure_inputs"] = sorted(
        semantic[0] for semantic in closure
      )
      payload["closure_size"] = len(closure)
      payload["zero_witnesses"] = [
        {
          "semantic": list(semantic),
          "original": list(original),
          "auxiliary": list(auxiliary),
        }
        for semantic, (original, auxiliary) in sorted(closure.items())
      ]
      last_completed = completed + offset + 1
      break
    shrink_this_clause = (
      not args.no_shrink_farkas
      and (completed + offset + 1) % args.shrink_farkas_every == 0
    )
    if not shrink_this_clause:
      core = support
    elif theory is None:
      core = solver.shrink_core(selected, support)
    else:
      core = theory.shrink_support(selected, support, remaining)
      exact_rows = tuple(selected[group] for group in core)
      if solver.primal(exact_rows).status != 2:
        # A numerical deletion is never allowed to weaken correctness.
        core = solver.shrink_core(selected, support)
    clause = tuple(
      selected[group]
      for group in core if len(solver.rows_by_group[group]) > 1
    )
    solver.clauses.append(clause)
    master.add_nogood(clause)
    iteration = completed + offset + 1
    last_completed = iteration
    print(json.dumps({
      "iteration": iteration,
      "farkas_support": len(support),
      "core": len(core),
      "clause": len(clause),
      "clauses": len(solver.clauses),
    }), flush=True)
    if args.checkpoint_every and iteration % args.checkpoint_every == 0:
      payload.update({
        "iterations": iteration,
        "status": "unknown",
        "clauses": solver.clauses,
      })
      save(args.checkpoint, payload)
  else:
    last_completed = completed + args.iterations

  # Account only for completed theory iterations.  The current master or LP
  # may have timed out without producing a reusable clause.
  completed = last_completed
  records = []
  if coefficients and status == "sat":
    records.append({
      "input_basis": list(args.input_basis),
      "output_basis": list(args.output_basis),
      "auxiliary_bits": args.auxiliary_bits,
      "coefficients": list(coefficients),
    })
  payload.update({
    "iterations": completed,
    "status": status,
    "clauses": solver.clauses,
    "coefficients": list(coefficients),
    "complete_semantics": status == "sat",
    "records": records,
  })
  save(args.checkpoint, payload)
  master.delete()
  if theory is not None:
    theory.delete()
  print(json.dumps({
    "status": status,
    "iterations": completed,
    "clauses": len(solver.clauses),
    "coefficients": len(coefficients),
    "active_fibers": len(active_inputs),
    "closure_fibers": payload.get("closure_size", 0),
  }), flush=True)


if __name__ == "__main__":
  main()
