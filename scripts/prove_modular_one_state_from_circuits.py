#!/usr/bin/env python3
"""Combine exact sparse-circuit constraints on one modular state bit.

Each input file is produced by ``analyze_modular_farkas_state_constraint``.
Unlike the four-row trade layer, a higher circuit generally forbids a
non-affine family of colorings.  This script treats the result as the exact
Boolean CSP it is, and asks SAT whether one global coloring of the valid
modular pairs survives every accumulated circuit (and optionally each
operand-swapped image).
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def _solver(name: str):
  from pysat.solvers import Solver

  candidates = [name]
  if name == "cadical":
    candidates = ["cadical195", "cadical153", "cadical103"]
  for candidate in candidates:
    try:
      return Solver(name=candidate), candidate
    except Exception:
      pass
  raise RuntimeError(f"no SAT backend is available from {candidates}")


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("constraints", type=Path, nargs="+")
  parser.add_argument("--include-swaps", action="store_true")
  parser.add_argument("--sat-solver", default="cadical")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  payloads = [
    json.loads(path.read_text(encoding="utf-8"))
    for path in args.constraints
  ]
  moduli = {int(payload["modulus"]) for payload in payloads}
  if len(moduli) != 1:
    raise ValueError("all circuit constraints must use the same modulus")
  modulus = moduli.pop()

  # For target one, every valid pair is determined by its nonzero left
  # operand.  Use the explicit circuit rows rather than assuming primality so
  # this checker also remains valid for future composite leaves.
  pairs = set()
  for payload in payloads:
    pairs.update(
      (int(left), int(right))
      for left, right, _quotient in payload["valid_pairs"]
    )
    if args.include_swaps:
      pairs.update(
        (int(right), int(left))
        for left, right, _quotient in payload["valid_pairs"]
      )
  ordered_pairs = tuple(sorted(pairs))
  variable = {pair: index + 1 for index, pair in enumerate(ordered_pairs)}
  solver, actual_solver = _solver(args.sat_solver)
  clause_count = 0

  def install(payload: dict, *, swapped: bool) -> None:
    nonlocal clause_count
    rows = tuple(
      (int(right), int(left)) if swapped else (int(left), int(right))
      for left, right, _quotient in payload["valid_pairs"]
    )
    for mask in map(int, payload["forbidden_colorings"]):
      solver.add_clause([
        -variable[pair] if (mask >> index) & 1 else variable[pair]
        for index, pair in enumerate(rows)
      ])
      clause_count += 1

  try:
    for payload in payloads:
      install(payload, swapped=False)
      if args.include_swaps:
        install(payload, swapped=True)
    complement_closed = all(
      bool(payload.get("complement_closed")) for payload in payloads
    )
    if complement_closed and ordered_pairs:
      # Every constraint is invariant under complementing the whole state
      # column, so this removes the unavoidable twofold symmetry.
      solver.add_clause([-variable[ordered_pairs[0]]])
      clause_count += 1
    satisfiable = solver.solve()
    coloring = None
    if satisfiable:
      positive = {literal for literal in solver.get_model() if literal > 0}
      coloring = tuple(
        (left, right, int(variable[left, right] in positive))
        for left, right in ordered_pairs
      )
  finally:
    solver.delete()

  result = {
    "format": "cryptoqubo.modular-one-state-circuit-csp.v1",
    "modulus": modulus,
    "sources": tuple(path.as_posix() for path in args.constraints),
    "include_swaps": bool(args.include_swaps),
    "solver": actual_solver,
    "semantic_variables_touched": len(ordered_pairs),
    "clauses": clause_count,
    "status": "sat" if satisfiable else "unsat",
    "one_state_impossible": not satisfiable,
    "surviving_coloring": coloring,
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
