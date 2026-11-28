#!/usr/bin/env python3
"""Branch one fixed modular-square core across selected missing fibers."""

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
  ExistentialModularSquareProblem,
  qubo_energy,
)


def save(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )
  temporary.replace(path)


def rank_missing_inputs(
    problem: ExistentialModularSquareProblem,
    covered: set[int],
    coefficients: tuple[float, ...],
    auxiliary_bits: int,
) -> list[tuple[float, int]]:
  groups = problem.semantic_groups()
  auxiliaries = tuple(itertools.product((0, 1), repeat=auxiliary_bits))
  ranked = []
  for operand in sorted(set(range(problem.modulus)) - covered):
    semantic = (operand, operand * operand % problem.modulus)
    gap = min(
      qubo_energy(coefficients, original, auxiliary)
      for original in groups[semantic]
      for auxiliary in auxiliaries
    )
    ranked.append((gap, operand))
  ranked.sort()
  return ranked


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("source", type=Path)
  parser.add_argument("--output-directory", type=Path, required=True)
  parser.add_argument("--easiest", type=int, default=6)
  parser.add_argument("--hardest", type=int, default=2)
  parser.add_argument("--workers", type=int, default=4)
  parser.add_argument("--threads-per-worker", type=int, default=2)
  parser.add_argument("--iterations", type=int, default=100000)
  parser.add_argument("--timeout", type=float, default=900)
  parser.add_argument("--seed", type=int, default=27000)
  args = parser.parse_args()

  source = args.source.resolve()
  payload = json.loads(source.read_text(encoding="utf-8"))
  if payload.get("relation") != "square":
    parser.error("source is not a modular-square checkpoint")
  if payload.get("status") != "core_sat" or not payload.get("coefficients"):
    parser.error("source must be a solved partial core")
  problem = ExistentialModularSquareProblem(
    int(payload["modulus"]),
    tuple(map(int, payload["input_basis"])),
    tuple(map(int, payload["output_basis"])),
  )
  auxiliary_bits = int(payload.get("auxiliary_bits", 0))
  covered = set(map(int, payload.get("closure_inputs", ())))
  ranked = rank_missing_inputs(
    problem, covered, tuple(map(float, payload["coefficients"])),
    auxiliary_bits,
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

  def run(index_gap_operand):
    index, (gap, operand) = index_gap_operand
    active = sorted((*covered, operand))
    stem = f"branch{index:02d}-add{operand}"
    checkpoint = args.output_directory / f"{stem}.json"
    command = [
      str(python), "scripts/search_modular_square_codebook_cegar.py",
      str(problem.modulus),
      "--input-basis", ",".join(map(str, problem.input_basis)),
      "--output-basis", ",".join(map(str, problem.output_basis)),
      "--auxiliary-bits", str(auxiliary_bits),
      "--semantic-inputs", ",".join(map(str, active)),
      "--iterations", str(args.iterations),
      "--timeout", str(args.timeout),
      "--seed", str(args.seed + index),
      "--theory-backend", "gurobi",
      "--threads", str(args.threads_per_worker),
      "--soft-memory-limit-gb", "5",
      "--shrink-farkas-every", "4",
      "--clause-source", str(source),
      "--witness-source", str(source),
      "--checkpoint", str(checkpoint),
      "--checkpoint-every", "25",
    ]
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
      "operand": operand,
      "gap": gap,
      "returncode": result.returncode,
      "status": outcome.get("status"),
      "active_fibers": len(active),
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
        "relation": "modular-square-semantic-core-branch",
        "source": str(source),
        "source_closure": len(covered),
        "candidates": len(selected),
        "completed": sorted(records, key=lambda item: item["branch"]),
      })
      print(json.dumps(records[-1]), flush=True)


if __name__ == "__main__":
  main()
