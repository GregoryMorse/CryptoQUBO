#!/usr/bin/env python3
"""Test one fixed pair of exposed-coordinate auxiliaries on a Q3 leaf."""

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
  parser.add_argument("first", type=int)
  parser.add_argument("second", type=int)
  parser.add_argument("--timeout", type=float, default=30.0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  source = json.loads(args.input.read_text(encoding="utf-8"))
  problem = ExistentialModularMultiplicationProblem(
    int(source["modulus"]), int(source.get("target", 1)),
    tuple(map(int, source["left_basis"])),
    tuple(map(int, source["right_basis"])),
  )
  if not 0 <= args.first < args.second < problem.n:
    parser.error("coordinates must satisfy 0 <= first < second < radix width")
  coefficients = tuple(map(int, source["coefficients"]))
  codebook = {}
  for semantic, rows in problem.semantic_groups().items():
    zeros = [row for row in rows if qubo_energy(coefficients, row, ()) == 0]
    if not zeros:
      raise ValueError(f"source misses semantic fiber {semantic}")
    codebook[semantic] = min(zeros, key=lambda row: (sum(row), row))
  auxiliary = {
    semantic: (row[args.first], row[args.second])
    for semantic, row in codebook.items()
  }
  started = time.monotonic()
  result = synthesize_existential_modular_multiplication_qubo(
    problem, 2, coefficient_bound=2, timeout=args.timeout, threads=1,
    fixed_codebook=codebook, fixed_auxiliary_codebook=auxiliary,
    soft_memory_limit_gb=4.0,
    seed=2026081500 + problem.n * args.first + args.second,
  )
  payload = {
    "method": "fixed-chart-coordinate-pair-duplication-q2",
    "source": str(args.input), "modulus": problem.modulus, "target": 1,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "coordinate_pair": [args.first, args.second],
    "radix_variables": problem.n, "auxiliary_count": 2,
    "total_variables": problem.n + 2, "coefficient_bound": 2,
    "status": result.status,
    "coefficients": (
      list(map(int, result.coefficients)) if result.coefficients else None
    ),
    "verified": bool(result.coefficients),
    "elapsed_seconds": time.monotonic() - started,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
