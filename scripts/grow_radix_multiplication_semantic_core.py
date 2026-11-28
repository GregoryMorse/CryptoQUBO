#!/usr/bin/env python3
"""Grow a solved redundant-radix multiplication core to the full graph."""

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

from sat_qubo.modular_qubo import qubo_energy
from sat_qubo.multiplication_qubo import ExistentialRadixMultiplicationProblem


def load(path: Path) -> dict:
  return json.loads(path.read_text(encoding="utf-8"))


def save(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )
  temporary.replace(path)


def fiber_gap(problem, coefficients, auxiliary_bits, pair) -> float:
  first, second = pair
  semantic = (first, second, first * second)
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
  parser.add_argument("--max-steps", type=int, default=64)
  parser.add_argument("--iterations-per-step", type=int, default=100000)
  parser.add_argument("--timeout-per-step", type=float, default=900)
  parser.add_argument("--threads", type=int, default=2)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=4.0)
  parser.add_argument("--seed", type=int, default=20000)
  args = parser.parse_args()

  current = args.source.resolve()
  first_payload = load(current)
  if first_payload.get("relation") != "radix-multiplication":
    parser.error("source is not a radix-multiplication checkpoint")
  problem = ExistentialRadixMultiplicationProblem(
    int(first_payload["first_maximum"]),
    int(first_payload["second_maximum"]),
    tuple(map(int, first_payload["first_basis"])),
    tuple(map(int, first_payload["second_basis"])),
    tuple(map(int, first_payload["output_basis"])),
  )
  auxiliary_bits = int(first_payload["auxiliary_bits"])
  args.output_directory.mkdir(parents=True, exist_ok=True)
  python = ROOT / ".venv" / "bin" / "python"
  if not python.exists():
    python = Path(sys.executable)
  summary_path = args.output_directory / "growth-summary.json"
  summary = {
    "relation": "radix-multiplication-semantic-core-growth",
    "source": str(current),
    "selection": args.selection,
    "first_basis": list(problem.first_basis),
    "second_basis": list(problem.second_basis),
    "output_basis": list(problem.output_basis),
    "auxiliary_bits": auxiliary_bits,
    "steps": [],
    "status": "running",
  }

  all_pairs = set(itertools.product(
    range(problem.first_maximum + 1),
    range(problem.second_maximum + 1),
  ))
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
    covered = {
      tuple(map(int, pair)) for pair in payload.get("closure_pairs", ())
    }
    missing = sorted(all_pairs - covered)
    if not missing:
      summary["status"] = "invalid-full-closure-status"
      break
    coefficients = tuple(map(float, payload["coefficients"]))
    gaps = {
      pair: fiber_gap(problem, coefficients, auxiliary_bits, pair)
      for pair in missing
    }
    ordered = sorted(
      missing,
      key=lambda pair: (gaps[pair], pair),
      reverse=args.selection == "hardest",
    )
    chosen = ordered[0]
    active = sorted((*covered, chosen))
    output = args.output_directory / (
      f"step{step:02d}-add{chosen[0]}x{chosen[1]}.json"
    )
    command = [
      str(python),
      "scripts/search_radix_multiplication_codebook_cegar.py",
      "--first-maximum", str(problem.first_maximum),
      "--second-maximum", str(problem.second_maximum),
      "--first-basis", ",".join(map(str, problem.first_basis)),
      "--second-basis", ",".join(map(str, problem.second_basis)),
      "--output-basis", ",".join(map(str, problem.output_basis)),
      "--auxiliary-bits", str(auxiliary_bits),
      "--semantic-pairs", ",".join(
        f"{first}:{second}" for first, second in active
      ),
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
    if payload.get("swap_operands_symmetry", False):
      command.append("--swap-operands-symmetry")
    environment = os.environ.copy()
    environment.update({
      "OPENBLAS_NUM_THREADS": "1",
      "OMP_NUM_THREADS": "1",
      "MKL_NUM_THREADS": "1",
    })
    with output.with_suffix(".log").open("ab") as stream:
      result = subprocess.run(
        command, cwd=ROOT, env=environment,
        stdout=stream, stderr=subprocess.STDOUT, check=False,
      )
    outcome = load(output) if output.exists() else {"status": "process_failure"}
    summary["steps"].append({
      "step": step,
      "source": str(current),
      "output": str(output),
      "added_pair": list(chosen),
      "added_gap": gaps[chosen],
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
