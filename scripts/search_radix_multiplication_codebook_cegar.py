#!/usr/bin/env python3
"""Exact CEGAR search for a redundant-radix multiplication graph QUBO."""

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

from sat_qubo.multiplication_qubo import (
  ExistentialBandRadixMultiplicationProblem,
  ExistentialRadixMultiplicationProblem,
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
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--first-maximum", type=int, required=True)
  parser.add_argument("--second-maximum", type=int, required=True)
  parser.add_argument("--first-minimum", type=int, default=0)
  parser.add_argument("--second-minimum", type=int, default=0)
  parser.add_argument("--first-step", type=int, default=1)
  parser.add_argument("--second-step", type=int, default=1)
  parser.add_argument("--first-basis", type=parse_basis, required=True)
  parser.add_argument("--second-basis", type=parse_basis, required=True)
  parser.add_argument("--output-basis", type=parse_basis, required=True)
  parser.add_argument("--auxiliary-bits", type=int, default=0)
  parser.add_argument(
    "--swap-operands-symmetry",
    action="store_true",
    help="require the QUBO energy to be invariant under exchanging operands",
  )
  parser.add_argument(
    "--equal-weight-symmetry",
    action="store_true",
    help=(
      "require invariance under permutations of coordinates having the same "
      "weight within each radix word"
    ),
  )
  parser.add_argument(
    "--semantic-pairs",
    help=(
      "comma-separated x:y products required to attain zero; omitted "
      "semantic products remain globally nonnegative"
    ),
  )
  parser.add_argument("--iterations", type=int, default=10000)
  parser.add_argument("--timeout", type=float)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--sat-backend", default="cadical195")
  parser.add_argument(
    "--theory-backend", choices=("scipy", "gurobi"), default="gurobi"
  )
  parser.add_argument("--threads", type=int, default=2)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=3.0)
  parser.add_argument("--no-shrink-farkas", action="store_true")
  parser.add_argument("--shrink-farkas-every", type=int, default=4)
  parser.add_argument("--checkpoint", type=Path, required=True)
  parser.add_argument(
    "--clause-source", type=Path, action="append", default=[]
  )
  parser.add_argument(
    "--witness-source", type=Path, action="append", default=[]
  )
  parser.add_argument("--checkpoint-every", type=int, default=25)
  args = parser.parse_args()
  if (
      args.auxiliary_bits < 0
      or args.shrink_farkas_every < 1
      or args.first_step < 1
      or args.second_step < 1
  ):
    parser.error("auxiliary count must be nonnegative and shrink interval positive")

  banded = (
    args.first_minimum != 0
    or args.second_minimum != 0
    or args.first_step != 1
    or args.second_step != 1
  )
  problem = (
    ExistentialBandRadixMultiplicationProblem(
      args.first_minimum,
      args.first_maximum,
      args.first_step,
      args.second_minimum,
      args.second_maximum,
      args.second_step,
      args.first_basis,
      args.second_basis,
      args.output_basis,
    )
    if banded else ExistentialRadixMultiplicationProblem(
      args.first_maximum,
      args.second_maximum,
      args.first_basis,
      args.second_basis,
      args.output_basis,
    )
  )
  if args.semantic_pairs:
    active_pairs = tuple(sorted({
      tuple(map(int, item.split(":", 1)))
      for item in args.semantic_pairs.split(",") if item
    }))
    if any(
        first not in (
          problem.first_values if banded
          else tuple(range(args.first_maximum + 1))
        )
        or second not in (
          problem.second_values if banded
          else tuple(range(args.second_maximum + 1))
        )
        for first, second in active_pairs
    ):
      parser.error("semantic pair is outside the operand ranges")
  else:
    active_pairs = tuple(
      itertools.product(
        (
          problem.first_values if banded
          else range(args.first_maximum + 1)
        ),
        (
          problem.second_values if banded
          else range(args.second_maximum + 1)
        ),
      )
    )
  active_semantics = tuple(
    (first, second, first * second) for first, second in active_pairs
  )
  partial_core = len(active_pairs) < len(problem.semantic_groups())
  symmetry_permutations = []
  if args.swap_operands_symmetry:
    if args.first_basis != args.second_basis:
      parser.error("operand-swap symmetry requires identical operand bases")
    width = len(args.first_basis)
    permutation = list(range(problem.n + args.auxiliary_bits))
    for index in range(width):
      permutation[index] = width + index
      permutation[width + index] = index
    symmetry_permutations.append(tuple(permutation))
  if args.equal_weight_symmetry:
    offset = 0
    for basis in (args.first_basis, args.second_basis, args.output_basis):
      positions_by_weight = {}
      for position, weight in enumerate(basis):
        positions_by_weight.setdefault(weight, []).append(offset + position)
      for positions in positions_by_weight.values():
        # Adjacent transpositions generate the complete permutation group of
        # equal-weight coordinates while keeping the generator list small.
        for first, second in zip(positions, positions[1:]):
          permutation = list(range(problem.n + args.auxiliary_bits))
          permutation[first], permutation[second] = (
            permutation[second], permutation[first]
          )
          symmetry_permutations.append(tuple(permutation))
      offset += len(basis)
  symmetry_permutations = tuple(symmetry_permutations)
  identity = {
    "relation": (
      "band-radix-multiplication" if banded else "radix-multiplication"
    ),
    "first_minimum": args.first_minimum,
    "first_maximum": args.first_maximum,
    "first_step": args.first_step,
    "second_minimum": args.second_minimum,
    "second_maximum": args.second_maximum,
    "second_step": args.second_step,
    "first_basis": list(args.first_basis),
    "second_basis": list(args.second_basis),
    "output_basis": list(args.output_basis),
    "auxiliary_bits": args.auxiliary_bits,
    "active_pairs": [list(pair) for pair in active_pairs],
    "swap_operands_symmetry": args.swap_operands_symmetry,
    "equal_weight_symmetry": args.equal_weight_symmetry,
  }
  payload = {
    **identity,
    "visible_variables": problem.n,
    "total_variables": problem.n + args.auxiliary_bits,
    "semantic_groups": len(problem.semantic_groups()),
    "iterations": 0,
    "status": "unknown",
    "clauses": [],
    "coefficients": [],
  }
  if args.checkpoint.exists():
    saved = json.loads(args.checkpoint.read_text(encoding="utf-8"))
    saved_identity = dict(saved)
    saved_identity.setdefault("first_minimum", 0)
    saved_identity.setdefault("first_step", 1)
    saved_identity.setdefault("second_minimum", 0)
    saved_identity.setdefault("second_step", 1)
    saved_identity.setdefault("swap_operands_symmetry", False)
    saved_identity.setdefault("equal_weight_symmetry", False)
    saved_identity.setdefault(
      "active_pairs",
      [list(pair) for pair in itertools.product(
        (
          problem.first_values if banded
          else range(args.first_maximum + 1)
        ),
        (
          problem.second_values if banded
          else range(args.second_maximum + 1)
        ),
      )],
    )
    if any(saved_identity.get(key) != value for key, value in identity.items()):
      raise ValueError("checkpoint does not match the requested relation")
    payload = saved

  source_identity_keys = (
    "relation", "first_minimum", "first_maximum", "first_step",
    "second_minimum", "second_maximum", "second_step", "first_basis",
    "second_basis", "output_basis", "auxiliary_bits",
    "swap_operands_symmetry", "equal_weight_symmetry",
  )
  def compatible_source(source, *, clauses: bool) -> bool:
    identity_defaults = {
      "first_minimum": 0,
      "first_step": 1,
      "second_minimum": 0,
      "second_step": 1,
    }
    for key in source_identity_keys:
      if key in {"swap_operands_symmetry", "equal_weight_symmetry"}:
        continue
      if source.get(key, identity_defaults.get(key)) != identity[key]:
        return False
    if not clauses:
      return True
    source_symmetries = (
      bool(source.get("swap_operands_symmetry", False)),
      bool(source.get("equal_weight_symmetry", False)),
    )
    target_symmetries = (
      bool(identity["swap_operands_symmetry"]),
      bool(identity["equal_weight_symmetry"]),
    )
    # An unrestricted infeasibility clause remains sound after restricting
    # coefficients to symmetry orbits.  The converse implication is false.
    return all(
      not source_restriction or target_restriction
      for source_restriction, target_restriction
      in zip(source_symmetries, target_symmetries)
    )
  preferred_lifted = {}
  for source_path in args.witness_source:
    source = json.loads(source_path.read_text(encoding="utf-8"))
    if not compatible_source(source, clauses=False):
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
    [tuple(map(int, clause)) for clause in payload.get("clauses", ())],
    auxiliary_bits=args.auxiliary_bits,
    seed=args.seed,
    active_semantics=active_semantics,
    preferred_lifted_codebook=preferred_lifted,
    coordinate_symmetry_permutations=symmetry_permutations,
  )
  if not args.checkpoint.exists():
    imported = 0
    existing = set(solver.clauses)
    for source_path in args.clause_source:
      source = json.loads(source_path.read_text(encoding="utf-8"))
      if not compatible_source(source, clauses=True):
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
          imported += 1
    payload["clause_sources"] = [str(path) for path in args.clause_source]
    payload["witness_sources"] = [str(path) for path in args.witness_source]
    payload["imported_clauses"] = imported
    payload["preferred_witnesses"] = len(preferred_lifted)
  master = IncrementalSatCodebookMaster(
    solver, solver.clauses, backend=args.sat_backend
  )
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
  closure = {}

  for offset in range(args.iterations):
    remaining = None if deadline is None else deadline - time.monotonic()
    if remaining is not None and remaining <= 0:
      status = "timeout"
      break
    selected = master.solve()
    if selected is None:
      status = "core_unsat" if partial_core else "unsat"
      last_completed = completed + offset
      break
    if theory is None:
      try:
        support = solver.farkas_support(selected, remaining)
      except TimeoutError:
        status = "timeout"
        break
    else:
      theory_status, theory_result = theory.check(selected, remaining)
      if theory_status == "timeout":
        status = "timeout"
        break
      if theory_status == "sat":
        support = None
      elif theory_status == "unsat":
        support = tuple(theory_result)
        trial = tuple(selected[group] for group in support)
        if not support or solver.primal(trial).status != 2:
          support = solver.farkas_support(selected, remaining)
      else:
        support = solver.farkas_support(selected, remaining)
    if support is None:
      primal = solver.primal(selected)
      if primal.status != 0:
        raise RuntimeError(primal.message)
      orbit_coefficients = _integerize(primal.x)
      verified, message, closure = solver.verify_active_qubo(
        orbit_coefficients
      )
      if not verified:
        raise RuntimeError(message)
      coefficients = tuple(
        int(value) for value in solver.expand_coefficients(orbit_coefficients)
      )
      status = (
        "sat"
        if len(closure) == len(problem.semantic_groups()) else "core_sat"
      )
      last_completed = completed + offset + 1
      break
    shrink = (
      not args.no_shrink_farkas
      and (completed + offset + 1) % args.shrink_farkas_every == 0
    )
    if not shrink:
      core = support
    elif theory is None:
      core = solver.shrink_core(selected, support)
    else:
      core = theory.shrink_support(selected, support, remaining)
      if solver.primal(tuple(selected[group] for group in core)).status != 2:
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
      "support": len(support),
      "core": len(core),
      "clause": len(clause),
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

  payload.update({
    "iterations": last_completed,
    "status": status,
    "clauses": solver.clauses,
    "coefficients": list(coefficients),
    "zero_witnesses": [
      {
        "semantic": list(semantic),
        "original": list(original),
        "auxiliary": list(auxiliary),
      }
      for semantic, (original, auxiliary) in sorted(closure.items())
    ],
    "closure_pairs": [
      [semantic[0], semantic[1]] for semantic in sorted(closure)
    ],
    "closure_size": len(closure),
    "complete_semantics": status == "sat",
    "coefficient_orbits": len(solver.feature_orbits),
  })
  save(args.checkpoint, payload)
  master.delete()
  if theory is not None:
    theory.delete()
  print(json.dumps({
    "status": status,
    "iterations": last_completed,
    "clauses": len(solver.clauses),
    "visible_variables": problem.n,
    "total_variables": problem.n + args.auxiliary_bits,
    "active_fibers": len(active_pairs),
    "closure_fibers": len(closure),
  }), flush=True)


if __name__ == "__main__":
  main()
