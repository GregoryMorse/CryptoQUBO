#!/usr/bin/env python3
"""Release small subsets of a partial QUBO's covered semantic codebook."""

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
  ExistentialModularMultiplicationProblem,
  qubo_energy,
  synthesize_existential_modular_multiplication_qubo,
)


def atomic_json(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("input", type=Path)
  parser.add_argument("--release-size", type=int, required=True)
  parser.add_argument("--pair-timeout", type=float, default=10.0)
  parser.add_argument("--wall-time", type=float, default=600.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=20260812)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--output-dir", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shard_count:
    parser.error("invalid shard index")
  initial = json.loads(args.input.read_text(encoding="utf-8"))
  problem = ExistentialModularMultiplicationProblem(
    int(initial["modulus"]), int(initial["target"]),
    tuple(map(int, initial["left_basis"])),
    tuple(map(int, initial["right_basis"])),
  )
  coefficients = tuple(map(int, initial["coefficients"]))
  groups = problem.semantic_groups()
  zeros = {
    semantic: tuple(row for row in rows
                    if qubo_energy(coefficients, row, ()) == 0)
    for semantic, rows in groups.items()
  }
  covered = tuple(sorted(semantic for semantic, rows in zeros.items() if rows))
  if not 0 <= args.release_size <= len(covered):
    parser.error("invalid release size")
  initial_witnesses = tuple(
    (semantic, rows[0], ()) for semantic, rows in sorted(zeros.items()) if rows
  )
  args.output_dir.mkdir(parents=True, exist_ok=True)
  checkpoint = args.output_dir / f"shard_{args.shard_index}.jsonl"
  completed = set()
  if checkpoint.exists():
    for line in checkpoint.read_text(encoding="utf-8").splitlines():
      if line.strip():
        completed.add(tuple(json.loads(line)["released_indices"]))
  started = time.monotonic()
  tested = exact_unsat = timeout = 0
  sat_payload = None
  with checkpoint.open("a", encoding="utf-8") as handle:
    for combination_index, released_indices in enumerate(
        itertools.combinations(range(len(covered)), args.release_size)):
      if combination_index % args.shard_count != args.shard_index:
        continue
      if released_indices in completed:
        continue
      remaining = args.wall_time - (time.monotonic() - started)
      if remaining <= 0:
        break
      released = {covered[index] for index in released_indices}
      candidate_codebook = {
        semantic: (
          tuple(rows)
          if semantic in released or not zeros[semantic]
          else zeros[semantic]
        )
        for semantic, rows in groups.items()
      }
      result = synthesize_existential_modular_multiplication_qubo(
        problem, 0, coefficient_bound=2,
        timeout=min(args.pair_timeout, remaining), threads=args.threads,
        soft_memory_limit_gb=2.0, seed=args.seed + combination_index,
        selector_formulation="indicator",
        initial_coefficients=coefficients,
        initial_zero_witnesses=initial_witnesses,
        candidate_codebook=candidate_codebook,
      )
      tested += 1
      if result.coefficients:
        status = "sat"
      elif result.status in {"unsat", "unsat_within_bound"}:
        status = "unsat"
        exact_unsat += 1
      else:
        status = result.status
        timeout += 1
      row = {
        "status": status,
        "released_indices": list(released_indices),
        "released_semantics": [list(covered[index])
                               for index in released_indices],
        "solver_status": result.status,
        "coefficients": list(result.coefficients),
        "zero_witnesses": list(result.zero_witnesses),
      }
      handle.write(json.dumps(row) + "\n")
      handle.flush()
      if result.coefficients:
        sat_payload = {
          **row,
          "modulus": problem.modulus, "target": problem.target,
          "left_basis": list(problem.left_basis),
          "right_basis": list(problem.right_basis),
          "variables": problem.n, "auxiliary_variables": 0,
          "max_abs_coefficient": max(map(abs, result.coefficients)),
          "verified": True, "release_size": args.release_size,
          "combination_index": combination_index,
          "elapsed_seconds": time.monotonic() - started,
        }
        atomic_json(args.output_dir / "SAT.json", sat_payload)
        print(json.dumps(sat_payload, indent=2), flush=True)
        break
      if tested <= 5 or tested % 10 == 0:
        print(f"tested={tested} unsat={exact_unsat} timeout={timeout}",
              flush=True)
  summary = {
    "status": "sat" if sat_payload else "not_found",
    "modulus": problem.modulus, "release_size": args.release_size,
    "covered_fibers": len(covered), "tested": tested,
    "exact_unsat": exact_unsat, "timeout": timeout,
    "shard_count": args.shard_count, "shard_index": args.shard_index,
    "elapsed_seconds": time.monotonic() - started,
  }
  atomic_json(args.output_dir / f"summary_{args.shard_index}.json", summary)
  print(json.dumps(summary, indent=2))


if __name__ == "__main__":
  main()
