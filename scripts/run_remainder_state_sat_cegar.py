#!/usr/bin/env python3
"""Selector-only CEGAR for deterministic checksum-remainder lifts.

Unlike the joint indicator MILP, the Boolean master contains only one-hot
representative selectors and learned Farkas nogoods.  Continuous QUBO
coefficients live entirely in the exact LP theory oracle.  This makes failure
to find the next codebook a logical SAT result rather than a mixed-integer
coefficient-search timeout.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))
SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
  sys.path.insert(0, str(SCRIPTS))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  verify_existential_modular_multiplication_qubo,
)
from search_modular_codebook_cegar import (
  CodebookCegar,
  IncrementalSatCodebookMaster,
)


def parse_basis(text: str) -> tuple[int, ...]:
  result = tuple(int(value) for value in text.split(",") if value)
  if not result:
    raise argparse.ArgumentTypeError("basis cannot be empty")
  return result


def parse_semantics(text: str) -> tuple[tuple[int, int], ...]:
  try:
    result = tuple(
      tuple(int(value) for value in item.split(":"))
      for item in text.split(";") if item
    )
  except ValueError as error:
    raise argparse.ArgumentTypeError(
      "semantics must have the form a:b;c:d"
    ) from error
  if not result or any(len(item) != 2 for item in result):
    raise argparse.ArgumentTypeError(
      "semantics must have the form a:b;c:d"
    )
  return result


def load_preferred(path: Path | None):
  if path is None:
    return None
  payload = json.loads(path.read_text(encoding="utf-8"))
  return {
    tuple(map(int, witness["semantic"])): (
      tuple(map(int, witness["original"])),
      tuple(map(int, witness.get("quotient", ())))
      + (int(witness["remainder_state"]),),
    )
    for witness in payload["zero_witnesses"]
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--left-basis", type=parse_basis, required=True)
  parser.add_argument("--right-basis", type=parse_basis)
  parser.add_argument("--omit-quotient", action="store_true")
  parser.add_argument(
    "--graph-first", action="store_true",
    help="use the checksum graph as a cheap first oracle, then verify full cube",
  )
  parser.add_argument("--iterations", type=int, default=10000)
  parser.add_argument(
    "--shrink-every", type=int, default=0,
    help="deletion-shrink every Nth conflict; zero keeps full supports",
  )
  parser.add_argument("--seed", type=int, default=41700)
  parser.add_argument("--initial-witnesses", type=Path)
  parser.add_argument(
    "--preference-rule",
    choices=("imbalance", "imbalance_high_weight", "center_weight"),
    help="prime-independent phase preference used when no witness seed is supplied",
  )
  parser.add_argument("--clause-source", type=Path)
  parser.add_argument(
    "--max-preference-exceptions", type=int,
    help="bound fibers departing from the selected preference rule",
  )
  parser.add_argument(
    "--max-imbalance-violations", type=int,
    help="bound fibers not minimizing left/right Hamming-weight imbalance",
  )
  parser.add_argument(
    "--imbalance-violation-semantics", type=parse_semantics,
    help=(
      "allow imbalance violations only in these semantic fibers; "
      "format a:b;c:d (a diagnostic restriction, not a family claim)"
    ),
  )
  parser.add_argument(
    "--complement-codebook", action="store_true",
    help="require representatives of negated semantic pairs to be bit complements",
  )
  parser.add_argument("--checkpoint-every", type=int, default=25)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  right_basis = args.right_basis or args.left_basis
  problem = ExistentialModularMultiplicationProblem(
    args.modulus, args.target, args.left_basis, right_basis
  )
  quotient_width = (
    0 if args.omit_quotient
    else max(1, (problem.n // 2).bit_length())
  )
  auxiliary_bits = quotient_width + 1

  def auxiliary(original):
    quotient, remainder = divmod(sum(original), 2)
    return tuple(
      (quotient >> bit) & 1 for bit in range(quotient_width)
    ) + (remainder,)

  semantic_groups = problem.semantic_groups()
  lifted_groups = {
    semantic: tuple((tuple(original), auxiliary(original)) for original in rows)
    for semantic, rows in semantic_groups.items()
  }
  preferred = load_preferred(args.initial_witnesses)
  if preferred is not None and args.preference_rule:
    parser.error("use either --initial-witnesses or --preference-rule")
  if preferred is None and args.preference_rule:
    left_width = len(problem.left_basis)

    def preference_key(lifted):
      original, _auxiliary = lifted
      left_weight = sum(original[:left_width])
      right_weight = sum(original[left_width:])
      imbalance = abs(left_weight - right_weight)
      total = left_weight + right_weight
      if args.preference_rule == "imbalance":
        return imbalance, total, original
      if args.preference_rule == "imbalance_high_weight":
        return imbalance, -total, original
      return abs(total - problem.n / 2), imbalance, original

    preferred = {
      semantic: min(rows, key=preference_key)
      for semantic, rows in lifted_groups.items()
    }
  if preferred is not None:
    expected_auxiliary = auxiliary_bits
    if any(len(aux) != expected_auxiliary for _original, aux in preferred.values()):
      raise ValueError("initial witnesses use a different state width")

  graph_lifted_rows = None
  if args.graph_first:
    graph_lifted_rows = tuple(
      (tuple(original), auxiliary(original))
      for original in itertools.product(
        (0, 1), repeat=problem.n
      )
    )
  codebook = CodebookCegar(
    problem,
    auxiliary_bits=auxiliary_bits,
    seed=args.seed,
    candidate_lifted_groups=lifted_groups,
    global_lifted_rows=graph_lifted_rows,
    preferred_lifted_codebook=preferred,
  )
  full_codebook = None
  if args.graph_first:
    full_codebook = CodebookCegar(
      problem,
      auxiliary_bits=auxiliary_bits,
      seed=args.seed,
      candidate_lifted_groups=lifted_groups,
      preferred_lifted_codebook=preferred,
    )
  if args.clause_source:
    source = json.loads(args.clause_source.read_text(encoding="utf-8"))
    for raw_clause in source.get("nogoods_lifted", ()):
      clause = []
      for item in raw_clause:
        lifted = (
          tuple(map(int, item["original"])),
          tuple(map(int, item["auxiliary"])),
        )
        clause.append(codebook.row_for_lifted[lifted])
      codebook.clauses.append(tuple(clause))
  master = IncrementalSatCodebookMaster(codebook, codebook.clauses)
  if args.max_preference_exceptions is not None:
    if preferred is None:
      parser.error(
        "--max-preference-exceptions requires a witness seed or preference rule"
      )
    master.add_preferred_exception_bound(args.max_preference_exceptions)
  if args.max_imbalance_violations is not None:
    left_width = len(problem.left_basis)
    allowed_rows = []
    for rows in codebook.rows_by_group:
      scores = {
        row: abs(
          sum(codebook.lifted[row][0][:left_width])
          - sum(codebook.lifted[row][0][left_width:])
        )
        for row in rows
      }
      minimum = min(scores.values())
      allowed_rows.append(tuple(
        row for row, score in scores.items() if score == minimum
      ))
    master.add_allowed_exception_bound(
      allowed_rows, args.max_imbalance_violations
    )
  if args.imbalance_violation_semantics is not None:
    left_width = len(problem.left_basis)
    exception_semantics = {
      (a % problem.modulus, b % problem.modulus)
      for a, b in args.imbalance_violation_semantics
    }
    unknown = exception_semantics.difference(semantic_groups)
    if unknown:
      parser.error(
        "--imbalance-violation-semantics contains non-solution fibers: "
        + repr(sorted(unknown))
      )
    allowed_rows = []
    for (semantic, _originals), rows in zip(
        codebook.groups, codebook.rows_by_group
    ):
      if semantic in exception_semantics:
        allowed_rows.append(tuple(rows))
        continue
      scores = {
        row: abs(
          sum(codebook.lifted[row][0][:left_width])
          - sum(codebook.lifted[row][0][left_width:])
        )
        for row in rows
      }
      minimum = min(scores.values())
      allowed_rows.append(tuple(
        row for row, score in scores.items() if score == minimum
      ))
    master.add_allowed_exception_bound(allowed_rows, 0)
  if args.complement_codebook:
    master.add_global_complement_codebook_symmetry()
  started = time.time()
  history = []
  status = "iteration_limit"
  coefficients = None
  selected = None

  def write_checkpoint() -> None:
    payload = {
      "format": "cryptoqubo.remainder-state-sat-cegar.v1",
      "status": status,
      "runtime_seconds": time.time() - started,
      "modulus": problem.modulus,
      "target": problem.target,
      "left_basis": list(problem.left_basis),
      "right_basis": list(problem.right_basis),
      "original_variables": problem.n,
      "quotient_variables": quotient_width,
      "remainder_state_variables": 1,
      "total_variables": problem.n + auxiliary_bits,
      "verification_domain": (
        "checksum_graph_then_full_cube"
        if args.graph_first else "full_cube"
      ),
      "semantic_fibers": len(codebook.groups),
      "representative_candidates": sum(map(len, codebook.rows_by_group)),
      "search_constraints": {
        "preference_rule": args.preference_rule,
        "max_preference_exceptions": args.max_preference_exceptions,
        "max_imbalance_violations": args.max_imbalance_violations,
        "imbalance_violation_semantics": (
          None if args.imbalance_violation_semantics is None
          else [list(item) for item in args.imbalance_violation_semantics]
        ),
        "complement_codebook": args.complement_codebook,
      },
      "iterations_completed": len(history),
      "learned_nogoods": len(codebook.clauses),
      "nogoods_lifted": [[
        {
          "original": list(codebook.lifted[row][0]),
          "auxiliary": list(codebook.lifted[row][1]),
        }
        for row in clause
      ] for clause in codebook.clauses],
      "history": history,
      "coefficients_flat_order": coefficients,
      "zero_witnesses": ([] if selected is None else [
        {
          "semantic": list(semantic),
          "original": list(codebook.lifted[row][0]),
          "auxiliary": list(codebook.lifted[row][1]),
        }
        for (semantic, _rows), row in zip(codebook.groups, selected)
      ]),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

  try:
    for iteration in range(1, args.iterations + 1):
      selected = master.solve()
      if selected is None:
        status = "selector_master_unsat"
        break
      oracle_started = time.time()
      primal = codebook.primal(selected)
      if primal.status == 0:
        full_selected = selected
        full_primal = primal
        if full_codebook is not None:
          full_selected = tuple(
            full_codebook.row_for_lifted[codebook.lifted[row]]
            for row in selected
          )
          full_primal = full_codebook.primal(full_selected)
        if full_primal.status == 0:
          candidate = tuple(float(value) for value in full_primal.x)
          verified, message, _witnesses = (
            verify_existential_modular_multiplication_qubo(
              problem, candidate, auxiliary_bits, tolerance=1e-6
            )
          )
          if not verified:
            raise RuntimeError(f"invalid primal construction: {message}")
          coefficients = list(candidate)
          history.append({
            "iteration": iteration,
            "oracle_status": "feasible",
            "oracle_runtime_seconds": time.time() - oracle_started,
          })
          status = "positive_full_cube_margin"
          break
        full_support = full_codebook.farkas_support(full_selected)
        if full_support is None:
          raise RuntimeError(
            "graph-feasible codebook had neither a full-cube separator nor "
            "a full-cube Farkas certificate"
          )
        shrink = args.shrink_every and iteration % args.shrink_every == 0
        full_core = (
          full_codebook.shrink_core(full_selected, full_support)
          if shrink else full_support
        )
        clause = tuple(
          selected[group]
          for group in full_core if len(codebook.rows_by_group[group]) > 1
        )
        codebook.clauses.append(clause)
        master.add_nogood(clause)
        history.append({
          "iteration": iteration,
          "oracle_status": "full_cube_infeasible_after_graph",
          "oracle_runtime_seconds": time.time() - oracle_started,
          "farkas_support_groups": len(full_support),
          "learned_clause_rows": len(clause),
          "deletion_shrunk": bool(shrink),
        })
        if not clause:
          status = "forced_rows_infeasible"
          break
        if iteration % args.checkpoint_every == 0:
          write_checkpoint()
        continue
      support = codebook.farkas_support(selected)
      if support is None:
        raise RuntimeError(
          "the theory oracle found neither a primal separator nor a "
          f"Farkas certificate: {primal.message}"
        )
      shrink = args.shrink_every and iteration % args.shrink_every == 0
      core = codebook.shrink_core(selected, support) if shrink else support
      clause = tuple(
        selected[group]
        for group in core if len(codebook.rows_by_group[group]) > 1
      )
      codebook.clauses.append(clause)
      master.add_nogood(clause)
      history.append({
        "iteration": iteration,
        "oracle_status": "infeasible",
        "primal_solver_status": int(primal.status),
        "primal_solver_message": primal.message,
        "oracle_runtime_seconds": time.time() - oracle_started,
        "farkas_support_groups": len(support),
        "learned_clause_rows": len(clause),
        "deletion_shrunk": bool(shrink),
      })
      if not clause:
        status = "forced_rows_infeasible"
        break
      if iteration % args.checkpoint_every == 0:
        write_checkpoint()
  finally:
    master.delete()
  write_checkpoint()
  print(json.dumps({
    "status": status,
    "runtime_seconds": time.time() - started,
    "iterations_completed": len(history),
    "learned_nogoods": len(codebook.clauses),
    "total_variables": problem.n + auxiliary_bits,
  }, indent=2))


if __name__ == "__main__":
  main()
