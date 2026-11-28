#!/usr/bin/env python3
"""Exhaust affine auxiliary states over a verified modular Q3 transversal."""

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
  parser.add_argument("--start-mask", type=int, default=0)
  parser.add_argument("--stop-mask", type=int)
  parser.add_argument("--timeout", type=float, default=5.0)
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

  function_bits = problem.n + 1  # affine constant is the high bit
  stop = args.stop_mask if args.stop_mask is not None else 1 << function_bits
  if not (0 <= args.start_mask <= stop <= 1 << function_bits):
    parser.error("invalid mask interval")
  args.output.parent.mkdir(parents=True, exist_ok=True)
  counts = {"sat": 0, "unsat": 0, "unknown": 0}
  started = time.monotonic()
  with args.output.open("a", encoding="utf-8") as stream:
    for mask in range(args.start_mask, stop):
      constant = (mask >> problem.n) & 1
      coordinate_mask = mask & ((1 << problem.n) - 1)
      auxiliary = {
        semantic: (
          constant ^ (sum(bit for index, bit in enumerate(row)
                          if coordinate_mask & (1 << index)) & 1),
        )
        for semantic, row in codebook.items()
      }
      solve_started = time.monotonic()
      result = synthesize_existential_modular_multiplication_qubo(
        problem, 1, coefficient_bound=2, timeout=args.timeout,
        threads=args.threads, fixed_codebook=codebook,
        fixed_auxiliary_codebook=auxiliary, soft_memory_limit_gb=4.0,
        seed=20260812 + mask,
      )
      status = (
        "sat" if result.coefficients else
        "unsat" if result.status in {"unsat", "unsat_within_bound"} else
        "unknown"
      )
      counts[status] += 1
      record = {
        "mask": mask,
        "constant": constant,
        "coordinate_mask": coordinate_mask,
        "status": status,
        "solver_status": result.status,
        "seconds": time.monotonic() - solve_started,
        "modulus": problem.modulus,
        "target": problem.target,
        "left_basis": list(problem.left_basis),
        "right_basis": list(problem.right_basis),
        "radix_variables": problem.n,
        "auxiliary_count": 1,
        "total_variables": problem.n + 1,
        "coefficient_bound": 2,
        "coefficients": (
          list(map(int, result.coefficients)) if result.coefficients else None
        ),
        "zero_witnesses": [
          {
            "semantic": list(semantic),
            "original": list(original),
            "auxiliary": list(auxiliary_word),
          }
          for semantic, original, auxiliary_word in result.zero_witnesses
        ],
        "verified": bool(result.coefficients),
      }
      stream.write(json.dumps(record, separators=(",", ":")) + "\n")
      stream.flush()
      if result.coefficients:
        print(json.dumps(record, indent=2), flush=True)
        break
  print(json.dumps({
    "start_mask": args.start_mask,
    "stop_mask": stop,
    "counts": counts,
    "elapsed_seconds": time.monotonic() - started,
  }), flush=True)


if __name__ == "__main__":
  main()
