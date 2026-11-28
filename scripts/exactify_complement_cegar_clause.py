#!/usr/bin/env python3
"""Rationally certify one retained complement-CEGAR no-good clause."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_complement_modular_qubo import ComplementInvariantCegar


def exactify(checkpoint_path: Path, clause_number: int):
  checkpoint = json.loads(checkpoint_path.read_text(encoding="utf-8"))
  clauses = checkpoint.get("clauses", ())
  if not 1 <= clause_number <= len(clauses):
    raise ValueError(
      f"clause number must be between 1 and {len(clauses)}, inclusive"
    )
  clause = tuple(map(int, clauses[clause_number - 1]))
  started = time.monotonic()
  solver = ComplementInvariantCegar(
    int(checkpoint["modulus"]),
    tuple(checkpoint["left_basis"]),
    tuple(checkpoint["right_basis"]),
    target=int(checkpoint.get("target", 1)),
    quotient_features=True,
  )
  learned = solver.exact_farkas_clause(clause)
  if learned is None:
    raise RuntimeError("retained clause is not exactly Farkas-infeasible")
  exact_clause, certificate = learned
  if set(exact_clause) - set(clause):
    raise AssertionError("exactified clause introduced an option")
  return {
    "analysis": "offline exact complement-CEGAR clause audit",
    "source_checkpoint": checkpoint_path.as_posix(),
    "modulus": checkpoint["modulus"],
    "target": checkpoint.get("target", 1),
    "left_basis": checkpoint["left_basis"],
    "right_basis": checkpoint["right_basis"],
    "clause_number_one_based": clause_number,
    "retained_clause": list(clause),
    "retained_clause_size": len(clause),
    "exact_clause": list(exact_clause),
    "exact_clause_size": len(exact_clause),
    "certificate": certificate,
    "seconds": round(time.monotonic() - started, 6),
  }


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("checkpoint", type=Path)
  parser.add_argument("clause_number", type=int)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  result = exactify(args.checkpoint, args.clause_number)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps(result, indent=2) + "\n", encoding="utf-8"
  )
  print(json.dumps({
    "modulus": result["modulus"],
    "clause_number": result["clause_number_one_based"],
    "retained_clause_size": result["retained_clause_size"],
    "exact_clause_size": result["exact_clause_size"],
    "lower_rows": len(result["certificate"]["lower_rows"]),
    "contradiction": result["certificate"]["contradiction"],
    "seconds": result["seconds"],
    "output": str(args.output),
  }))


if __name__ == "__main__":
  main()
