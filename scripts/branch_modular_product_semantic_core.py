#!/usr/bin/env python3
"""Branch one fixed modular-product core across selected missing fibers."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import itertools
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  qubo_energy,
)


def fully_covered_lefts(
    problem: ExistentialModularMultiplicationProblem,
    covered_semantics: set[tuple[int, int]],
) -> set[int]:
  """Return left residues whose complete (possibly nonunit) fiber is closed."""
  groups = problem.semantic_groups()
  semantics_by_left: dict[int, set[tuple[int, int]]] = {}
  for semantic in groups:
    semantics_by_left.setdefault(semantic[0], set()).add(semantic)
  return {
    left for left, semantics in semantics_by_left.items()
    if semantics <= covered_semantics
  }


def rank_missing_lefts(
    problem: ExistentialModularMultiplicationProblem,
    covered_lefts: set[int],
    coefficients: tuple[float, ...],
    auxiliary_bits: int,
) -> list[tuple[float, int]]:
  """Rank uncovered left residues by their hardest semantic minimum."""
  groups = problem.semantic_groups()
  auxiliaries = tuple(itertools.product((0, 1), repeat=auxiliary_bits))
  ranked = []
  for left in sorted({semantic[0] for semantic in groups} - covered_lefts):
    semantics = [semantic for semantic in groups if semantic[0] == left]
    gap = max(
      min(
        qubo_energy(coefficients, original, auxiliary)
        for original in groups[semantic]
        for auxiliary in auxiliaries
      )
      for semantic in semantics
    )
    ranked.append((gap, left))
  ranked.sort()
  return ranked


def save(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("source", type=Path)
  parser.add_argument("--output-directory", type=Path, required=True)
  parser.add_argument("--easiest", type=int, default=6)
  parser.add_argument("--hardest", type=int, default=2)
  parser.add_argument("--workers", type=int, default=4)
  parser.add_argument("--threads-per-worker", type=int, default=2)
  parser.add_argument("--iterations", type=int, default=100000)
  parser.add_argument("--timeout", type=float, default=600)
  parser.add_argument("--seed", type=int, default=23000)
  parser.add_argument(
    "--operand-swap-symmetry", action="store_true",
    help="restrict every child search to x/y-symmetric QUBO coefficients",
  )
  args = parser.parse_args()

  source = args.source.resolve()
  payload = json.loads(source.read_text(encoding="utf-8"))
  if payload.get("status") != "core_sat":
    parser.error("source must be a solved partial core")
  if payload.get("operand_swap_symmetry", False) and not args.operand_swap_symmetry:
    parser.error(
      "a symmetry-restricted source has restricted learned clauses; retain "
      "--operand-swap-symmetry or start an unrestricted search without them"
    )
  problem = ExistentialModularMultiplicationProblem(
    int(payload["modulus"]), int(payload["target"]),
    tuple(map(int, payload["left_basis"])),
    tuple(map(int, payload["right_basis"])),
  )
  auxiliary_bits = int(payload.get("auxiliary_bits", 0))
  groups = problem.semantic_groups()
  covered_semantics = {
    tuple(map(int, semantic))
    for semantic in payload.get("closure_semantics", ())
  }
  covered_lefts = fully_covered_lefts(problem, covered_semantics)
  coefficients = tuple(map(float, payload["coefficients"]))
  ranked = rank_missing_lefts(
    problem, covered_lefts, coefficients, auxiliary_bits
  )
  tail = ranked[-args.hardest:] if args.hardest else []
  selected = list(dict.fromkeys((*ranked[:args.easiest], *tail)))
  args.output_directory.mkdir(parents=True, exist_ok=True)
  python = ROOT / ".venv" / "bin" / "python"
  if not python.exists():
    python = Path(sys.executable)
  environment = os.environ.copy()
  environment.update({
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
  })

  def run(index_gap_left):
    index, (gap, left) = index_gap_left
    active_lefts = sorted((*covered_lefts, left))
    stem = f"branch{index:02d}-add{left}"
    checkpoint = args.output_directory / f"{stem}.json"
    command = [
      str(python), "scripts/search_modular_codebook_cegar.py",
      str(problem.modulus), "--target", str(problem.target),
      "--left-basis", ",".join(map(str, problem.left_basis)),
      "--right-basis", ",".join(map(str, problem.right_basis)),
      "--auxiliary-bits", str(auxiliary_bits),
      "--semantic-lefts", ",".join(map(str, active_lefts)),
      "--iterations", str(args.iterations),
      "--timeout", str(args.timeout),
      "--seed", str(args.seed + index),
      "--master", "sat", "--theory-backend", "gurobi",
      "--threads", str(args.threads_per_worker),
      "--soft-memory-limit-gb", "5", "--shrink-farkas-every", "4",
      "--clause-source", str(source), "--witness-source", str(source),
      "--checkpoint", str(checkpoint), "--checkpoint-every", "25",
    ]
    if args.operand_swap_symmetry:
      command.append("--operand-swap-symmetry")
    with checkpoint.with_suffix(".log").open("ab") as stream:
      result = subprocess.run(
        command, cwd=ROOT, env=environment,
        stdout=stream, stderr=subprocess.STDOUT, check=False,
      )
    outcome = (
      json.loads(checkpoint.read_text(encoding="utf-8"))
      if checkpoint.exists() else {"status": "process_failure"}
    )
    coefficients = outcome.get("coefficients") or ()
    return {
      "branch": index,
      "left": left,
      "gap": gap,
      "returncode": result.returncode,
      "status": outcome.get("status"),
      "active_fibers": outcome.get("active_semantic_count"),
      "closure_fibers": outcome.get("closure_size"),
      "iterations": outcome.get("iterations"),
      "maximum_absolute_coefficient": (
        max(map(abs, coefficients)) if coefficients else None
      ),
      "nonzero_coefficients": (
        sum(coefficient != 0 for coefficient in coefficients)
        if coefficients else None
      ),
      "checkpoint": str(checkpoint),
    }

  records = []
  manifest = args.output_directory / "manifest.json"
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = {
      pool.submit(run, item): item for item in enumerate(selected)
    }
    for future in as_completed(futures):
      records.append(future.result())
      save(manifest, {
        "relation": "modular-product-semantic-core-branch",
        "source": str(source),
        "source_closure": len(covered_semantics),
        "candidates": len(selected),
        "completed": sorted(records, key=lambda item: item["branch"]),
      })
      print(json.dumps(records[-1]), flush=True)


if __name__ == "__main__":
  main()
