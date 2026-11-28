#!/usr/bin/env python3
"""Polish a legacy one-shot certificate with its discovered fixed codebook."""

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
  parser.add_argument("--modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--timeout", type=float, default=30.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  source_text = args.input.read_text(encoding="utf-8")
  try:
    source = json.loads(source_text)
  except json.JSONDecodeError:
    records = [
      json.loads(line) for line in source_text.splitlines() if line.strip()
    ]
    candidates = [
      record for record in records
      if record.get("status") == "sat" and record.get("coefficients")
    ]
    if not candidates:
      raise ValueError(f"{args.input} contains no SAT certificate")
    source = min(
      candidates,
      key=lambda record: (
        record.get("max_abs_coefficient", float("inf")),
        record.get("pair_index", float("inf")),
      ),
    )
  if args.modulus is None and "modulus" not in source:
    parser.error("--modulus is required when the source omits it")
  coefficients = tuple(map(int, source["coefficients"]))
  problem = ExistentialModularMultiplicationProblem(
    int(source.get("modulus", args.modulus)),
    int(source.get("target", args.target)),
    tuple(map(int, source["left_basis"])),
    tuple(map(int, source["right_basis"])),
    _coverage_proved=True,
  )
  codebook = {}
  for semantic, rows in problem.semantic_groups().items():
    zeros = [row for row in rows if qubo_energy(coefficients, row, ()) == 0]
    if not zeros:
      raise ValueError(f"source misses semantic fiber {semantic}")
    codebook[semantic] = min(zeros, key=lambda row: (sum(row), row))

  original_bound = max(map(abs, coefficients))
  lower, upper = 1, original_bound
  best = coefficients
  searches = []
  started = time.monotonic()
  while lower <= upper:
    bound = (lower + upper) // 2
    solve_started = time.monotonic()
    result = synthesize_existential_modular_multiplication_qubo(
      problem, 0, coefficient_bound=bound, timeout=args.timeout,
      threads=args.threads, fixed_codebook=codebook,
      soft_memory_limit_gb=4.0,
    )
    searches.append({
      "bound": bound, "status": result.status,
      "seconds": time.monotonic() - solve_started,
    })
    if result.coefficients:
      best = tuple(map(int, result.coefficients))
      upper = max(map(abs, best)) - 1
    elif result.status in {"unsat", "unsat_within_bound"}:
      lower = bound + 1
    else:
      # Unknown bounds cannot support a minimum claim.  Continue upward only
      # to seek an improved feasible certificate.
      lower = bound + 1

  best_bound = max(map(abs, best))
  l1_started = time.monotonic()
  l1 = synthesize_existential_modular_multiplication_qubo(
    problem, 0, coefficient_bound=best_bound, timeout=args.timeout,
    threads=args.threads, fixed_codebook=codebook, minimize_l1=True,
    soft_memory_limit_gb=4.0,
  )
  searches.append({
    "bound": best_bound, "objective": "l1", "status": l1.status,
    "seconds": time.monotonic() - l1_started,
  })
  if l1.coefficients:
    best = tuple(map(int, l1.coefficients))
  payload = {
    "method": "fixed-codebook-coefficient-polish",
    "source": str(args.input),
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "original_max_abs_coefficient": original_bound,
    "max_abs_coefficient": max(map(abs, best)),
    "nonzero": sum(value != 0 for value in best),
    "l1": sum(map(abs, best)),
    "coefficients": list(best),
    "fixed_codebook": [
      {"semantic": list(semantic), "row": list(row)}
      for semantic, row in sorted(codebook.items())
    ],
    "searches": searches,
    "elapsed_seconds": time.monotonic() - started,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
