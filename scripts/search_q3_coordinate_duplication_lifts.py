#!/usr/bin/env python3
"""Test fixed-chart Q2 lifts obtained by duplicating each Q3 input bit."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  qubo_energy,
  synthesize_existential_modular_multiplication_qubo,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("input", type=Path)
  parser.add_argument("--timeout", type=float, default=45.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  source = json.loads(args.input.read_text(encoding="utf-8"))
  problem = ExistentialModularMultiplicationProblem(
    int(source["modulus"]), int(source.get("target", 1)),
    tuple(map(int, source["left_basis"])),
    tuple(map(int, source["right_basis"])),
  )
  coefficients = tuple(map(int, source["coefficients"]))
  codebook = {}
  for semantic, rows in problem.semantic_groups().items():
    zeros = [row for row in rows if qubo_energy(coefficients, row, ()) == 0]
    if not zeros:
      raise ValueError(f"source misses semantic fiber {semantic}")
    codebook[semantic] = min(zeros, key=lambda row: (sum(row), row))

  records = []
  for coordinate in range(problem.n):
    auxiliary = {
      semantic: (row[coordinate],) for semantic, row in codebook.items()
    }
    started = time.monotonic()
    result = synthesize_existential_modular_multiplication_qubo(
      problem, 1, coefficient_bound=2, timeout=args.timeout,
      threads=args.threads, fixed_codebook=codebook,
      fixed_auxiliary_codebook=auxiliary, soft_memory_limit_gb=4.0,
      seed=20260812 + coordinate,
    )
    record = {
      "coordinate": coordinate,
      "side": "left" if coordinate < len(problem.left_basis) else "right",
      "side_coordinate": (
        coordinate if coordinate < len(problem.left_basis)
        else coordinate - len(problem.left_basis)
      ),
      "status": result.status,
      "elapsed_seconds": time.monotonic() - started,
      "coefficients": (
        list(map(int, result.coefficients)) if result.coefficients else None
      ),
      "verified": bool(result.coefficients),
    }
    records.append(record)
    print(json.dumps(record), flush=True)
    if result.coefficients:
      break
  payload = {
    "method": "fixed-chart-coordinate-duplication-q2-lifts",
    "source": str(args.input),
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "radix_variables": problem.n,
    "auxiliary_count": 1,
    "total_variables": problem.n + 1,
    "coefficient_bound": 2,
    "records": records,
    "sat": any(record["verified"] for record in records),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
