#!/usr/bin/env python3
"""Independently verify a five-state transversal-master UNSAT result.

The Benders master has one Boolean choice for each of the 512 inverse
semantics.  Every independently separator-validated core forbids one partial
choice assignment and therefore becomes one ordinary CNF clause.  This tool
reconstructs the complete affine-relation orbit, adds the terminal run's new
cores, and asks a second exact SAT backend to decide the finite master.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

from pysat.solvers import Solver

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_dyadic_five_state_transversal_benders import (
  _expand_full_relation_affine_orbit,
  _read_imported_cuts,
  _setup,
)


def verify(cut_paths: list[Path], terminal: Path, solver: str) -> dict:
  imported_compact = _read_imported_cuts(cut_paths)
  *_prefix, labels, _inherited, _packed = _setup()
  imported_orbit, automorphisms = _expand_full_relation_affine_orbit(
    imported_compact, labels,
  )
  payload = json.loads(terminal.read_text(encoding="utf-8"))
  if payload.get("termination") != "master infeasible":
    raise ValueError("terminal artifact is not a master-infeasible run")
  terminal_compact = tuple(
    tuple(sorted(zip(map(int, record["rows"]),
                     map(int, record["choices"]))))
    for record in payload.get("cuts", ())
  )
  terminal_orbit, _ = _expand_full_relation_affine_orbit(
    terminal_compact, labels,
  )
  records = tuple(sorted(set(imported_orbit) | set(terminal_orbit)))
  clauses = [
    [(row + 1) if selected == 0 else -(row + 1)
     for row, selected in record]
    for record in records
  ]
  with Solver(name=solver, bootstrap_with=clauses) as sat:
    satisfiable = sat.solve()
    statistics = sat.accum_stats()
  return {
    "format": "cryptoqubo.dyadic-five-state-master-unsat-audit.v1",
    "verified": not satisfiable,
    "solver": solver,
    "variables": 512,
    "imported_compact_cuts": len(imported_compact),
    "terminal_compact_cuts": len(terminal_compact),
    "relation_affine_automorphisms": automorphisms,
    "imported_orbit_cuts": len(imported_orbit),
    "terminal_orbit_cuts": len(terminal_orbit),
    "distinct_cnf_clauses": len(clauses),
    "satisfiable": satisfiable,
    "statistics": statistics,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--cut-path", type=Path, action="append", required=True)
  parser.add_argument("--terminal", type=Path, required=True)
  parser.add_argument("--solver", default="cadical195")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = verify(args.cut_path, args.terminal, args.solver)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps(payload))
  if not payload["verified"]:
    raise SystemExit(1)


if __name__ == "__main__":
  main()
