#!/usr/bin/env python3
"""Grow a solved modular-square semantic core toward a full catalog entry.

Each step keeps every zero fiber discovered by the previous QUBO, imports
sound Farkas nogoods whose rows remain active, reuses its lifted witnesses as
SAT phase preferences, and adds one uncovered fiber.  The next fiber can be
chosen by minimum or maximum energy gap under the current certificate.
"""

from __future__ import annotations

import argparse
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
from scripts.scan_modular_square_bases import parse_basis


def load(path: Path) -> dict:
  return json.loads(path.read_text(encoding="utf-8"))


def save(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )
  temporary.replace(path)


def minimum_fiber_energy(
    problem: ExistentialModularSquareProblem,
    coefficients: tuple[float, ...],
    auxiliary_bits: int,
    operand: int,
) -> float:
  semantic = (operand, operand * operand % problem.modulus)
  return min(
    qubo_energy(coefficients, original, auxiliary)
    for original in problem.semantic_groups()[semantic]
    for auxiliary in itertools.product((0, 1), repeat=auxiliary_bits)
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("source", type=Path)
  parser.add_argument("--output-directory", type=Path, required=True)
  parser.add_argument(
    "--selection", choices=("easiest", "hardest"), default="easiest"
  )
  parser.add_argument("--max-steps", type=int, default=16)
  parser.add_argument("--iterations-per-step", type=int, default=100000)
  parser.add_argument("--timeout-per-step", type=float, default=1800)
  parser.add_argument("--threads", type=int, default=2)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=4.0)
  parser.add_argument("--seed", type=int, default=17001)
  args = parser.parse_args()
  if args.max_steps < 1 or args.iterations_per_step < 1:
    parser.error("step and iteration counts must be positive")

  source = args.source.resolve()
  first = load(source)
  if first.get("relation") != "square":
    parser.error("source is not a modular-square checkpoint")
  problem = ExistentialModularSquareProblem(
    int(first["modulus"]),
    tuple(map(int, first["input_basis"])),
    tuple(map(int, first["output_basis"])),
  )
  auxiliary_bits = int(first["auxiliary_bits"])
  args.output_directory.mkdir(parents=True, exist_ok=True)
  python = ROOT / ".venv" / "bin" / "python"
  if not python.exists():
    python = Path(sys.executable)
  summary_path = args.output_directory / "growth-summary.json"
  summary = {
    "relation": "square-semantic-core-growth",
    "modulus": problem.modulus,
    "input_basis": list(problem.input_basis),
    "output_basis": list(problem.output_basis),
    "auxiliary_bits": auxiliary_bits,
    "selection": args.selection,
    "source": str(source),
    "steps": [],
    "status": "running",
  }
  current = source

  for step in range(1, args.max_steps + 1):
    payload = load(current)
    if payload.get("status") == "sat":
      summary["status"] = "sat"
      summary["result"] = str(current)
      break
    if payload.get("status") != "core_sat" or not payload.get("coefficients"):
      summary["status"] = f"stopped:{payload.get('status', 'unknown')}"
      summary["result"] = str(current)
      break
    covered = set(map(int, payload.get("closure_inputs", ())))
    missing = sorted(set(range(problem.modulus)) - covered)
    if not missing:
      summary["status"] = "invalid-full-closure-status"
      break
    coefficients = tuple(map(float, payload["coefficients"]))
    gaps = {
      operand: minimum_fiber_energy(
        problem, coefficients, auxiliary_bits, operand
      )
      for operand in missing
    }
    reverse = args.selection == "hardest"
    chosen = sorted(
      missing,
      key=lambda operand: (gaps[operand], operand),
      reverse=reverse,
    )[0]
    active = sorted((*covered, chosen))
    output = args.output_directory / f"step{step:02d}-add{chosen}.json"
    log = output.with_suffix(".log")
    command = [
      str(python),
      "scripts/search_modular_square_codebook_cegar.py",
      str(problem.modulus),
      "--input-basis", ",".join(map(str, problem.input_basis)),
      "--output-basis", ",".join(map(str, problem.output_basis)),
      "--auxiliary-bits", str(auxiliary_bits),
      "--semantic-inputs", ",".join(map(str, active)),
      "--iterations", str(args.iterations_per_step),
      "--timeout", str(args.timeout_per_step),
      "--seed", str(args.seed + step),
      "--theory-backend", "gurobi",
      "--threads", str(args.threads),
      "--soft-memory-limit-gb", str(args.soft_memory_limit_gb),
      "--shrink-farkas-every", "4",
      "--clause-source", str(current),
      "--witness-source", str(current),
      "--checkpoint", str(output),
      "--checkpoint-every", "25",
    ]
    environment = os.environ.copy()
    environment.update({
      "OPENBLAS_NUM_THREADS": "1",
      "OMP_NUM_THREADS": "1",
      "MKL_NUM_THREADS": "1",
    })
    with log.open("ab") as stream:
      result = subprocess.run(
        command,
        cwd=ROOT,
        env=environment,
        stdout=stream,
        stderr=subprocess.STDOUT,
        check=False,
      )
    outcome = load(output) if output.exists() else {"status": "process_failure"}
    summary["steps"].append({
      "step": step,
      "source": str(current),
      "output": str(output),
      "added_input": chosen,
      "added_gap": gaps[chosen],
      "missing_gaps": gaps,
      "returncode": result.returncode,
      "status": outcome.get("status"),
      "active_fibers": len(active),
      "closure_fibers": outcome.get("closure_size"),
      "iterations": outcome.get("iterations"),
    })
    save(summary_path, summary)
    if result.returncode or outcome.get("status") not in {"core_sat", "sat"}:
      summary["status"] = f"stopped:{outcome.get('status', 'process_failure')}"
      summary["result"] = str(output)
      break
    current = output
  else:
    summary["status"] = "step_limit"
    summary["result"] = str(current)

  save(summary_path, summary)
  print(json.dumps({
    "status": summary["status"],
    "steps": len(summary["steps"]),
    "result": summary.get("result"),
  }), flush=True)


if __name__ == "__main__":
  main()
