#!/usr/bin/env python3
"""Run a bounded parallel exact-indicator sweep for missing catalog entries."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import random
import subprocess
import sys
import threading
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import gap_free_subset_sum_bases
from scripts.rank_complement_radices import (
  rank_symmetric_complement_radices,
)
from scripts.rank_quadratic_radices import rank_quadratic_radices


def _slug(basis: tuple[int, ...]) -> str:
  return "-".join(map(str, basis))


def _save(path: Path, payload: dict[str, object]) -> None:
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(
    json.dumps(payload, indent=2, sort_keys=True) + "\n",
    encoding="utf-8",
  )
  temporary.replace(path)


def candidate_bases(
    modulus: int,
    width: int,
    *,
    target: int = 1,
    source_limit: int,
    random_limit: int,
    seed: int,
    include_geometry: bool = True,
) -> tuple[tuple[int, ...], ...]:
  """Combine representation, quadratic-geometry, and uniform candidates."""
  representation = tuple(
    basis for _score, basis in rank_symmetric_complement_radices(
      modulus, width, source_limit, target=target
    )
  )
  geometry = (
    tuple(
      tuple(row["basis"]) for row in rank_quadratic_radices(
        modulus,
        width,
        target=target,
        limit=source_limit,
        prefilter_limit=max(5_000, source_limit),
      )
    )
    if include_geometry else ()
  )
  if random_limit:
    all_bases = tuple(gap_free_subset_sum_bases(modulus, width))
    generator = random.Random(seed)
    random_candidates = tuple(generator.sample(
      all_bases, min(random_limit, len(all_bases))
    ))
  else:
    random_candidates = ()
  # Preserve source priority while removing duplicates.
  return tuple(dict.fromkeys(
    (*representation, *geometry, *random_candidates)
  ))


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--moduli", default="71,73")
  parser.add_argument(
    "--cases",
    help=(
      "comma-separated modulus:target:width cases; overrides --moduli and "
      "--width"
    ),
  )
  parser.add_argument("--width", type=int, default=8)
  parser.add_argument("--source-limit", type=int, default=24)
  parser.add_argument("--random-limit", type=int, default=24)
  parser.add_argument(
    "--skip-geometry",
    action="store_true",
    help="omit the more expensive degree-two geometry ranking",
  )
  parser.add_argument("--workers", type=int, default=20)
  parser.add_argument("--timeout", type=float, default=1800.0)
  parser.add_argument("--seed", type=int, default=90000)
  parser.add_argument(
    "--model",
    choices=(
      "complement",
      "full",
      "alternating",
      "alternating-source",
      "fixed-transfer",
    ),
    default="complement",
    help=(
      "joint complement MIP, full normalized QUBO, unseeded/source-seeded "
      "zero-auxiliary alternating LP, or fixed-codebook transfer"
    ),
  )
  parser.add_argument(
    "--symmetric-only",
    action="store_true",
    help="test only equal left/right radices",
  )
  parser.add_argument("--source-modulus", type=int, default=67)
  parser.add_argument(
    "--source-moduli",
    help=(
      "comma-separated same-width catalog sources for fixed-transfer; "
      "defaults to --source-modulus"
    ),
  )
  parser.add_argument("--source-target", type=int, default=1)
  parser.add_argument("--choice-rank", type=int, default=0)
  parser.add_argument("--top-k", type=int, default=1)
  parser.add_argument("--restarts", type=int, default=1)
  parser.add_argument("--steps", type=int, default=8)
  parser.add_argument("--separation-batch", type=int, default=1024)
  parser.add_argument(
    "--lp-backend",
    choices=("gurobi", "scipy"),
    default="gurobi",
    help="continuous LP backend for alternating complement searches",
  )
  parser.add_argument("--threads-per-job", type=int, default=1)
  parser.add_argument(
    "--output-directory",
    type=Path,
    default=Path(
      "research_results/fixed_modular_qubo/indicator_sweep_20260726"
    ),
  )
  args = parser.parse_args()
  cases = (
    tuple(
      tuple(map(int, item.split(":")))
      for item in args.cases.split(",") if item
    )
    if args.cases else
    tuple(
      (int(value), 1, args.width)
      for value in args.moduli.split(",") if value
    )
  )
  if any(len(case) != 3 for case in cases):
    raise ValueError("every case must be modulus:target:width")
  if args.workers < 1 or args.timeout <= 0:
    raise ValueError("workers and timeout must be positive")
  args.output_directory.mkdir(parents=True, exist_ok=True)

  jobs = []
  bases_by_modulus = {}
  for modulus, target, width in cases:
    bases = candidate_bases(
      modulus,
      width,
      target=target,
      source_limit=args.source_limit,
      random_limit=args.random_limit,
      seed=args.seed + modulus + target,
      include_geometry=not args.skip_geometry,
    )
    bases_by_modulus[f"{modulus}:{target}:{width}"] = [
      list(basis) for basis in bases
    ]
    # Symmetric radices match every existing catalog success from 43 onward.
    # Pairing adjacent candidates adds asymmetric coverage at only one extra
    # job per basis instead of taking the full Cartesian product.
    for index, left in enumerate(bases):
      jobs.append((modulus, target, width, left, left, "symmetric"))
      if not args.symmetric_only and len(bases) > 1:
        right = bases[(index + 1) % len(bases)]
        jobs.append((
          modulus, target, width, left, right, "adjacent-asymmetric"
        ))

  manifest_path = args.output_directory / "manifest.json"
  state: dict[str, object] = {
    "search": "parallel-native-indicator-prime-frontier",
    "started": time.time(),
    "timeout_per_job": args.timeout,
    "workers": args.workers,
    "model": args.model,
    "bases": bases_by_modulus,
    "jobs": {},
  }
  lock = threading.Lock()
  _save(manifest_path, state)

  def run(job_number, job):
    modulus, target, _width, left, right, family = job
    name = f"n{modulus}-k{target}-{job_number:04d}-{family}"
    checkpoint = args.output_directory / f"{name}.json"
    log = args.output_directory / f"{name}.log"
    if checkpoint.exists():
      saved = json.loads(checkpoint.read_text(encoding="utf-8"))
      if saved.get("status") in {"sat", "unsat"}:
        return name, saved["status"], 0, 0.0
    common = [
      str(modulus),
      "--target", str(target),
      "--left-basis", ",".join(map(str, left)),
      "--right-basis", ",".join(map(str, right)),
    ]
    if args.model == "complement":
      command = [
        sys.executable,
        str(ROOT / "scripts" / "search_complement_modular_qubo.py"),
        *common,
        "--normalized-joint-milp",
        "--selector-formulation", "indicator",
        "--lp-backend", "gurobi",
        "--timeout", str(args.timeout),
        "--seed", str(args.seed + job_number),
        "--checkpoint", str(checkpoint),
      ]
    elif args.model in {"alternating", "alternating-source"}:
      command = [
        sys.executable,
        str(ROOT / "scripts" / "search_complement_modular_qubo.py"),
        *common,
        "--alternating-lp",
        "--lp-backend", args.lp_backend,
        "--restarts", str(args.restarts),
        "--steps", str(args.steps),
        "--separation-batch", str(args.separation_batch),
        "--threads", str(args.threads_per_job),
        "--soft-memory-limit-gb", "4",
        "--timeout", str(args.timeout),
        "--seed", str(args.seed + job_number),
        "--checkpoint", str(checkpoint),
      ]
      if args.model == "alternating-source":
        command.extend([
          "--initial-source-modulus", str(args.source_modulus),
          "--initial-source-target", str(args.source_target),
        ])
    elif args.model == "fixed-transfer":
      command = [
        sys.executable,
        str(ROOT / "scripts" / "transfer_modular_codebook.py"),
        *common,
        "--source-modulus", str(args.source_modulus),
        "--source-target", str(args.source_target),
        "--choice-rank", str(args.choice_rank),
        "--top-k", str(args.top_k),
        "--backend", "gurobi-separated",
        "--timeout", str(args.timeout),
        "--seed", str(args.seed + job_number),
        "--output", str(checkpoint),
      ]
      if args.source_moduli:
        command.extend(["--source-moduli", args.source_moduli])
    else:
      command = [
        sys.executable,
        str(ROOT / "scripts" / "search_fixed_modular_qubo.py"),
        *common,
        "--auxiliary-bits", "0",
        "--normalized",
        "--selector-formulation", "indicator",
        "--timeout", str(args.timeout),
        "--seed", str(args.seed + job_number),
        "--threads", "2",
        "--soft-memory-limit-gb", "4",
        "--output", str(checkpoint),
      ]
    started = time.monotonic()
    with log.open("w", encoding="utf-8") as output:
      try:
        completed = subprocess.run(
          command,
          cwd=ROOT,
          stdout=output,
          stderr=subprocess.STDOUT,
          check=False,
          timeout=args.timeout + 120.0,
        )
      except subprocess.TimeoutExpired:
        return (
          name,
          "hard_timeout",
          -1,
          time.monotonic() - started,
        )
    elapsed = time.monotonic() - started
    status = "process_error"
    if checkpoint.exists():
      status = json.loads(
        checkpoint.read_text(encoding="utf-8")
      ).get("status", "unknown")
    return name, status, completed.returncode, elapsed

  with ThreadPoolExecutor(max_workers=args.workers) as executor:
    futures = {
      executor.submit(run, number, job): (number, job)
      for number, job in enumerate(jobs)
    }
    for future in as_completed(futures):
      number, job = futures[future]
      try:
        name, status, returncode, elapsed = future.result()
      except Exception as error:  # preserve the rest of the campaign
        name = f"job-{number:04d}"
        status = "runner_error"
        returncode = -1
        elapsed = 0.0
        detail = repr(error)
      else:
        detail = None
      with lock:
        state["jobs"][name] = {
          "modulus": job[0],
          "target": job[1],
          "width": job[2],
          "left_basis": list(job[3]),
          "right_basis": list(job[4]),
          "family": job[5],
          "status": status,
          "returncode": returncode,
          "elapsed_seconds": elapsed,
          "error": detail,
        }
        _save(manifest_path, state)
      print(json.dumps({
        "job": name,
        "status": status,
        "elapsed_seconds": round(elapsed, 3),
      }), flush=True)
  state["finished"] = time.time()
  _save(manifest_path, state)


if __name__ == "__main__":
  main()
