#!/usr/bin/env python3
"""Branch one solved radix-multiplication core across missing fibers."""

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

from sat_qubo.modular_qubo import qubo_energy
from sat_qubo.multiplication_qubo import ExistentialRadixMultiplicationProblem


def save(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("source", type=Path)
  parser.add_argument("--output-directory", type=Path, required=True)
  parser.add_argument("--easiest", type=int, default=6)
  parser.add_argument("--hardest", type=int, default=2)
  parser.add_argument("--workers", type=int, default=4)
  parser.add_argument("--threads-per-worker", type=int, default=2)
  parser.add_argument("--iterations", type=int, default=100000)
  parser.add_argument("--timeout", type=float, default=900)
  parser.add_argument("--seed", type=int, default=21000)
  args = parser.parse_args()
  if args.easiest < 0 or args.hardest < 0 or args.workers < 1:
    parser.error("branch counts must be nonnegative and workers positive")

  source = args.source.resolve()
  payload = json.loads(source.read_text(encoding="utf-8"))
  if payload.get("status") != "core_sat":
    parser.error("source must be a solved partial core")
  problem = ExistentialRadixMultiplicationProblem(
    int(payload["first_maximum"]),
    int(payload["second_maximum"]),
    tuple(map(int, payload["first_basis"])),
    tuple(map(int, payload["second_basis"])),
    tuple(map(int, payload["output_basis"])),
  )
  auxiliary_bits = int(payload["auxiliary_bits"])
  covered = {tuple(map(int, pair)) for pair in payload["closure_pairs"]}
  missing = sorted(
    set(itertools.product(
      range(problem.first_maximum + 1),
      range(problem.second_maximum + 1),
    )) - covered
  )
  if payload.get("swap_operands_symmetry", False):
    missing = [pair for pair in missing if pair[0] <= pair[1]]
  coefficients = tuple(map(float, payload["coefficients"]))
  auxiliaries = tuple(itertools.product((0, 1), repeat=auxiliary_bits))
  groups = problem.semantic_groups()
  ranked = []
  for pair in missing:
    semantic = (pair[0], pair[1], pair[0] * pair[1])
    gap = min(
      qubo_energy(coefficients, original, auxiliary)
      for original in groups[semantic] for auxiliary in auxiliaries
    )
    ranked.append((gap, pair))
  ranked.sort()
  selected = ranked[:args.easiest]
  if args.hardest:
    selected.extend(ranked[-args.hardest:])
  # Preserve order while removing overlap on small missing sets.
  selected = list(dict.fromkeys(selected))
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

  def run(index_gap_pair):
    index, (gap, pair) = index_gap_pair
    active = sorted((*covered, pair))
    stem = f"branch{index:02d}-add{pair[0]}x{pair[1]}"
    checkpoint = args.output_directory / f"{stem}.json"
    log = args.output_directory / f"{stem}.log"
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
      "--iterations", str(args.iterations),
      "--timeout", str(args.timeout),
      "--seed", str(args.seed + index),
      "--theory-backend", "gurobi",
      "--threads", str(args.threads_per_worker),
      "--soft-memory-limit-gb", "4",
      "--shrink-farkas-every", "4",
      "--clause-source", str(source),
      "--witness-source", str(source),
      "--checkpoint", str(checkpoint),
      "--checkpoint-every", "25",
    ]
    if payload.get("swap_operands_symmetry", False):
      command.append("--swap-operands-symmetry")
    if payload.get("equal_weight_symmetry", False):
      command.append("--equal-weight-symmetry")
    with log.open("ab") as stream:
      result = subprocess.run(
        command, cwd=ROOT, env=environment,
        stdout=stream, stderr=subprocess.STDOUT, check=False,
      )
    outcome = (
      json.loads(checkpoint.read_text(encoding="utf-8"))
      if checkpoint.exists() else {"status": "process_failure"}
    )
    return {
      "branch": index,
      "pair": list(pair),
      "gap": gap,
      "returncode": result.returncode,
      "status": outcome.get("status"),
      "active_fibers": len(active),
      "closure_fibers": outcome.get("closure_size"),
      "iterations": outcome.get("iterations"),
      "checkpoint": str(checkpoint),
    }

  records = []
  manifest = args.output_directory / "manifest.json"
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = {
      pool.submit(run, item): item for item in enumerate(selected)
    }
    for future in as_completed(futures):
      record = future.result()
      records.append(record)
      save(manifest, {
        "relation": "radix-multiplication-core-branch",
        "source": str(source),
        "source_closure": len(covered),
        "candidates": len(selected),
        "completed": sorted(records, key=lambda item: item["branch"]),
      })
      print(json.dumps(record), flush=True)


if __name__ == "__main__":
  main()
