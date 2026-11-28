#!/usr/bin/env python3
"""Grow a fixed modular-product core toward full semantic coverage."""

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
  ExistentialModularMultiplicationProblem,
  qubo_energy,
)
from scripts.branch_modular_product_semantic_core import fully_covered_lefts


def load(path: Path) -> dict:
  return json.loads(path.read_text(encoding="utf-8"))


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
  parser.add_argument(
    "--selection", choices=("easiest", "hardest"), default="easiest"
  )
  parser.add_argument(
    "--granularity", choices=("left", "pair"), default="left",
    help="grow whole left fibers or one exact semantic pair at a time",
  )
  parser.add_argument("--max-steps", type=int, default=128)
  parser.add_argument("--iterations-per-step", type=int, default=100000)
  parser.add_argument("--timeout-per-step", type=float, default=900)
  parser.add_argument("--threads", type=int, default=2)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=5.0)
  parser.add_argument("--seed", type=int, default=22000)
  parser.add_argument(
    "--operand-swap-symmetry", action="store_true",
    help="restrict each growth step to x/y-symmetric QUBO coefficients",
  )
  args = parser.parse_args()

  current = args.source.resolve()
  first_payload = load(current)
  if (
      first_payload.get("operand_swap_symmetry", False)
      and not args.operand_swap_symmetry
  ):
    parser.error(
      "a symmetry-restricted source has restricted learned clauses; retain "
      "--operand-swap-symmetry or start an unrestricted search without them"
    )
  problem = ExistentialModularMultiplicationProblem(
    int(first_payload["modulus"]),
    int(first_payload["target"]),
    tuple(map(int, first_payload["left_basis"])),
    tuple(map(int, first_payload["right_basis"])),
  )
  auxiliary_bits = int(first_payload.get("auxiliary_bits", 0))
  groups = problem.semantic_groups()
  all_lefts = {semantic[0] for semantic in groups}
  args.output_directory.mkdir(parents=True, exist_ok=True)
  summary_path = args.output_directory / "growth-summary.json"
  summary = {
    "relation": "modular-product-semantic-core-growth",
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "auxiliary_bits": auxiliary_bits,
    "selection": args.selection,
    "granularity": args.granularity,
    "source": str(current),
    "steps": [],
    "status": "running",
  }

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
    closure_semantics = {
      tuple(map(int, semantic))
      for semantic in payload.get("closure_semantics", ())
    }
    covered_lefts = fully_covered_lefts(problem, closure_semantics)
    covered_items = (
      closure_semantics if args.granularity == "pair" else covered_lefts
    )
    all_items = set(groups) if args.granularity == "pair" else all_lefts
    missing = sorted(all_items - covered_items)
    if not missing:
      summary["status"] = "invalid-full-closure-status"
      break
    coefficients = tuple(map(float, payload["coefficients"]))
    auxiliaries = tuple(itertools.product((0, 1), repeat=auxiliary_bits))
    gaps = {}
    for item in missing:
      semantic_groups = (
        (item,) if args.granularity == "pair" else
        tuple(semantic for semantic in groups if semantic[0] == item)
      )
      gaps[item] = max(
        min(
          qubo_energy(coefficients, original, auxiliary)
          for original in groups[semantic]
          for auxiliary in auxiliaries
        )
        for semantic in semantic_groups
      )
    chosen = sorted(
      missing,
      key=lambda item: (gaps[item], item),
      reverse=args.selection == "hardest",
    )[0]
    active_lefts = sorted((*covered_lefts, chosen)) if args.granularity == "left" else None
    active_pairs = sorted((*closure_semantics, chosen)) if args.granularity == "pair" else None
    chosen_name = (
      f"{chosen[0]}x{chosen[1]}" if args.granularity == "pair" else str(chosen)
    )
    output = args.output_directory / f"step{step:02d}-add{chosen_name}.json"
    command = [
      str(ROOT / ".venv" / "bin" / "python"),
      "scripts/search_modular_codebook_cegar.py",
      str(problem.modulus),
      "--target", str(problem.target),
      "--left-basis", ",".join(map(str, problem.left_basis)),
      "--right-basis", ",".join(map(str, problem.right_basis)),
      "--auxiliary-bits", str(auxiliary_bits),
      "--iterations", str(args.iterations_per_step),
      "--timeout", str(args.timeout_per_step),
      "--seed", str(args.seed + step),
      "--master", "sat",
      "--theory-backend", "gurobi",
      "--threads", str(args.threads),
      "--soft-memory-limit-gb", str(args.soft_memory_limit_gb),
      "--shrink-farkas-every", "4",
      "--clause-source", str(current),
      "--witness-source", str(current),
      "--checkpoint", str(output),
      "--checkpoint-every", "25",
    ]
    if args.operand_swap_symmetry:
      command.append("--operand-swap-symmetry")
    if args.granularity == "pair":
      command.extend((
        "--semantic-pairs",
        ",".join(f"{left}:{right}" for left, right in active_pairs),
      ))
    else:
      command.extend((
        "--semantic-lefts", ",".join(map(str, active_lefts)),
      ))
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
      "added_left": chosen if args.granularity == "left" else None,
      "added_pair": list(chosen) if args.granularity == "pair" else None,
      "added_gap": gaps[chosen],
      "returncode": result.returncode,
      "status": outcome.get("status"),
      "active_fibers": outcome.get("active_semantic_count"),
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
