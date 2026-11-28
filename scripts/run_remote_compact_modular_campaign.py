#!/usr/bin/env python3
"""Run a bounded, resumable campaign for compact modular QUBO discoveries.

This is deliberately a search runner, not a catalog importer.  It only writes
per-job logs and atomic solver checkpoints.  A reported construction must be
recovered, independently verified, and pass the catalog density policy before
it is promoted.
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.rank_complement_radices import (
  rank_symmetric_complement_radices,
  representation_counts,
)
from scripts.rank_quadratic_radices import rank_quadratic_radices


PYTHON = ROOT / ".venv" / "bin" / "python"


def compact_name(basis: tuple[int, ...]) -> str:
  return "-".join(map(str, basis))


def complement_job(
    modulus: int,
    target: int,
    left: tuple[int, ...],
    right: tuple[int, ...],
    seed: int,
    backend: str,
    timeout: int = 1800,
    initial_source: int | None = None,
) -> tuple[str, list[str], Path]:
  source_suffix = "" if initial_source is None else f"-source{initial_source}"
  name = (
    f"product-n{modulus}-k{target}-l{compact_name(left)}"
    f"-r{compact_name(right)}-s{seed}-{backend}{source_suffix}"
  )
  checkpoint = ROOT / "checkpoints" / f"{name}.json"
  command = [
    str(PYTHON),
    "scripts/search_complement_modular_qubo.py",
    str(modulus),
    "--target", str(target),
    "--left-basis", ",".join(map(str, left)),
    "--right-basis", ",".join(map(str, right)),
    "--alternating-lp",
    "--lp-backend", backend,
    "--threads", "4" if backend == "gurobi" else "1",
    "--soft-memory-limit-gb", "4",
    "--restarts", "120",
    "--steps", "80",
    "--separation-batch", "256",
    "--timeout", str(timeout),
    "--seed", str(seed),
    "--checkpoint", str(checkpoint),
  ]
  if initial_source is not None:
    command.extend((
      "--initial-source-modulus", str(initial_source),
      "--initial-source-target", "1",
    ))
  return name, command, checkpoint


def square_job(
    output: tuple[int, ...],
    seed: int,
    *,
    exceptions: int | None,
    backend: str,
    timeout: int = 1800,
) -> tuple[str, list[str], Path]:
  input_basis = (1, 1, 1, 4, 7, 14)
  suffix = "free" if exceptions is None else f"e{exceptions}"
  name = (
    f"square-n29-o{compact_name(output)}-{suffix}-s{seed}-{backend}"
  )
  checkpoint = ROOT / "checkpoints" / f"{name}.json"
  command = [
    str(PYTHON),
    "scripts/search_modular_square_codebook_cegar.py",
    "29",
    "--input-basis", ",".join(map(str, input_basis)),
    "--output-basis", ",".join(map(str, output)),
    "--iterations", "10000",
    "--timeout", str(timeout),
    "--seed", str(seed),
    "--theory-backend", backend,
    "--threads", "4" if backend == "gurobi" else "1",
    "--soft-memory-limit-gb", "4",
    "--no-shrink-farkas",
    "--checkpoint-every", "10",
    "--checkpoint", str(checkpoint),
  ]
  if exceptions is not None:
    command.extend(("--max-output-exceptions", str(exceptions)))
  return name, command, checkpoint


def jobs(backend: str = "scipy") -> list[tuple[str, list[str], Path]]:
  result: list[tuple[str, list[str], Path]] = []

  prime_bases = {
    59: (
      (1, 1, 1, 3, 6, 9, 15, 23),
      (1, 1, 1, 3, 3, 7, 14, 29),
      (1, 1, 1, 3, 6, 9, 14, 24),
      (1, 1, 1, 3, 3, 8, 15, 27),
      (1, 1, 1, 1, 1, 4, 8, 14, 28),
      (1, 1, 1, 1, 1, 4, 7, 15, 28),
    ),
    61: (
      (1, 1, 1, 3, 3, 8, 14, 30),
      (1, 1, 1, 3, 3, 7, 15, 30),
      (1, 1, 1, 3, 3, 8, 16, 28),
      (1, 1, 1, 3, 3, 8, 15, 29),
      (1, 1, 1, 1, 1, 4, 8, 15, 29),
      (1, 1, 1, 1, 1, 4, 7, 15, 30),
    ),
  }
  for modulus, bases in prime_bases.items():
    # Symmetric width-nine searches explore the density-limit frontier.
    for basis in bases[-2:]:
      for seed in (0, 17, 43):
        result.append(complement_job(
          modulus, 1, basis, basis, seed, backend
        ))
    # Width-eight cross-pairs test the asymmetric codebooks missed by the
    # earlier symmetric scans while staying well below the density limit.
    for index in range(4):
      result.append(complement_job(
        modulus, 1, bases[index], bases[(index + 1) % 4], 101 + index,
        backend
      ))

  bases_81 = (
    (1, 1, 1, 1, 2, 5, 10, 20, 40),
    (1, 1, 1, 1, 3, 6, 8, 20, 40),
    (1, 1, 1, 2, 4, 8, 16, 16, 32),
  )
  for target in (3, 9):
    for index, left in enumerate(bases_81):
      right = bases_81[(index + 1) % len(bases_81)]
      result.append(complement_job(
        81, target, left, right, 200 + 10 * target + index, backend
      ))
      result.append(complement_job(
        81, target, left, left, 300 + 10 * target + index, backend
      ))

  bases_128 = (
    (1, 1, 2, 4, 8, 16, 32, 64),
    (1, 2, 2, 4, 8, 16, 32, 63),
    (1, 2, 4, 4, 8, 16, 32, 61),
  )
  for target in (2, 4, 8, 16):
    for index, left in enumerate(bases_128):
      right = bases_128[(index + 1) % len(bases_128)]
      result.append(complement_job(
        128, target, left, right, 400 + 10 * target + index, backend
      ))

  square_outputs = (
    (11, 14, 16, 22, 24),
    (10, 12, 13, 24, 28),
    (6, 16, 19, 22, 24),
    (6, 10, 20, 23, 28),
    (6, 10, 19, 22, 24),
    (5, 7, 13, 15, 18),
  )
  for index, output in enumerate(square_outputs):
    result.append(square_job(
      output, 500 + index, exceptions=None, backend=backend
    ))
    result.append(square_job(
      output, 600 + index, exceptions=6, backend=backend
    ))
  return result


def prime_frontier_jobs(
    backend: str = "gurobi",
) -> list[tuple[str, list[str], Path]]:
  """Build a compact breadth wave for the next unsolved unit primes."""
  result = []
  primes = (67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113)
  for modulus in primes:
    ranked = rank_symmetric_complement_radices(
      modulus, 8, 6, target=1
    )
    width_eight = [basis for _score, basis in ranked]
    candidates = [
      (width_eight[0], width_eight[0]),
      (width_eight[0], width_eight[1]),
    ]

    # One extra coordinate still leaves 18 total variables, well inside the
    # 21-variable catalog threshold for these seven-bit moduli.  Split the
    # largest weight at several scales to create high-multiplicity width-nine
    # radices without exhaustively enumerating the much larger partition
    # space.
    expanded = []
    for basis in width_eight[:3]:
      largest = basis[-1]
      for first in (1, max(1, largest // 3), largest // 2):
        second = largest - first
        if second < 1:
          continue
        candidate = tuple(sorted((*basis[:-1], first, second)))
        if (
            candidate not in expanded
            and all(representation_counts(modulus, candidate))
        ):
          expanded.append(candidate)
    candidates.extend((basis, basis) for basis in expanded[:3])
    for index, (left, right) in enumerate(candidates):
      result.append(complement_job(
        modulus,
        1,
        left,
        right,
        10_000 + 10 * modulus + index,
        backend,
        timeout=2700,
      ))
  return result


def power_two_frontier_jobs(
    backend: str = "gurobi",
) -> list[tuple[str, list[str], Path]]:
  """Search redundant complement radices for the missing modulo-128 classes."""
  seeds = (
    (1, 1, 2, 4, 8, 16, 32, 64),
    (1, 2, 2, 4, 8, 16, 32, 63),
    (1, 2, 4, 4, 8, 16, 32, 61),
  )

  def split_largest(
      basis: tuple[int, ...], first: int
  ) -> tuple[int, ...]:
    largest = basis[-1]
    return tuple(sorted((*basis[:-1], first, largest - first)))

  width_nine = []
  for basis in seeds:
    largest = basis[-1]
    for first in (1, largest // 3, largest // 2):
      candidate = split_largest(basis, first)
      if (
          candidate not in width_nine
          and all(representation_counts(128, candidate))
      ):
        width_nine.append(candidate)
  width_ten = []
  for basis in width_nine[:4]:
    largest = basis[-1]
    for first in (1, largest // 2):
      candidate = split_largest(basis, first)
      if (
          candidate not in width_ten
          and all(representation_counts(128, candidate))
      ):
        width_ten.append(candidate)

  result = []
  for target in (2, 4, 8, 16, 32):
    pairs = [
      (width_nine[0], width_nine[0]),
      (width_nine[1], width_nine[1]),
      (width_nine[2], width_nine[2]),
      (width_nine[0], width_nine[1]),
      (width_ten[0], width_ten[0]),
      (width_ten[1], width_ten[1]),
    ]
    for index, (left, right) in enumerate(pairs):
      result.append(complement_job(
        128,
        target,
        left,
        right,
        20_000 + 10 * target + index,
        backend,
        timeout=2700,
      ))
  return result


def n81_geometry_jobs(
    backend: str = "gurobi",
) -> list[tuple[str, list[str], Path]]:
  """Search a degree-two-ranked, nonduplicate radix wave at n=81."""
  priority_bases = (
    (1, 1, 1, 1, 2, 5, 10, 20, 40),
    (1, 1, 1, 1, 3, 6, 8, 20, 40),
    (1, 1, 1, 2, 4, 8, 16, 16, 32),
  )
  previously_searched = set(priority_bases)
  result = []
  for target in (3, 9):
    priority_pairs = (
      (priority_bases[0], priority_bases[0]),
      (priority_bases[1], priority_bases[1]),
      (priority_bases[1], priority_bases[2]),
      (priority_bases[2], priority_bases[1]),
    )
    for pair_index, (left, right) in enumerate(priority_pairs):
      for source_index, source in enumerate((None, 59, 61, 67)):
        result.append(complement_job(
          81,
          target,
          left,
          right,
          31_000 + 1_000 * target + 10 * pair_index + source_index,
          backend,
          timeout=1800,
          initial_source=source,
        ))

    ranked = rank_quadratic_radices(
      81,
      9,
      target=target,
      limit=12,
      prefilter_limit=1_000,
    )
    ordered = tuple(
      tuple(record["basis"]) for record in ranked
    )
    fresh = tuple(
      basis for basis in ordered if basis not in previously_searched
    )
    if len(fresh) < 4:
      raise RuntimeError(
        f"the n=81,k={target} geometric shortlist lacks four fresh bases"
      )
    pairs = [(basis, basis) for basis in fresh[:4]]
    cross_candidates = [
      *((ordered[0], basis) for basis in fresh[:4]),
      *((fresh[0], basis) for basis in fresh[1:]),
    ]
    for pair in cross_candidates:
      if pair not in pairs:
        pairs.append(pair)
      if len(pairs) == 6:
        break
    if len(pairs) != 6:
      raise RuntimeError(
        f"the n=81,k={target} geometric shortlist lacks six unique pairs"
      )
    for index, (left, right) in enumerate(pairs):
      result.append(complement_job(
        81,
        target,
        left,
        right,
        30_000 + 100 * target + index,
        backend,
        timeout=1800,
      ))
  return result


def prime_pattern_jobs(
    backend: str = "gurobi",
) -> list[tuple[str, list[str], Path]]:
  """Deep multistarts on the repeated-one pattern behind 59 and 61."""
  candidates = {
    71: (
      (1, 1, 1, 1, 1, 4, 9, 18, 35),
      (1, 1, 1, 1, 1, 5, 10, 18, 33),
      (1, 1, 1, 1, 1, 5, 10, 19, 32),
    ),
    73: (
      (1, 1, 1, 1, 1, 5, 9, 18, 36),
      (1, 1, 1, 1, 1, 5, 10, 18, 35),
      (1, 1, 1, 1, 1, 5, 10, 19, 34),
    ),
  }
  result = []
  for modulus, bases in candidates.items():
    for basis_index, basis in enumerate(bases):
      if sum(basis) % modulus:
        raise ValueError(
          f"complement radix does not sum to zero modulo {modulus}: {basis}"
        )
      for source_index, source in enumerate((None, 59, 61, 67)):
        result.append(complement_job(
          modulus,
          1,
          basis,
          basis,
          40_000 + 100 * modulus + 10 * basis_index + source_index,
          backend,
          timeout=1800,
          initial_source=source,
        ))
  return result


def prime_pattern_correction_jobs(
    backend: str = "gurobi",
) -> list[tuple[str, list[str], Path]]:
  """Retry the corrected first modulus-73 repeated-one radix only."""
  basis = (1, 1, 1, 1, 1, 5, 9, 18, 36)
  return [
    complement_job(
      73,
      1,
      basis,
      basis,
      47_400 + source_index,
      backend,
      timeout=1800,
      initial_source=source,
    )
    for source_index, source in enumerate((None, 59, 61, 67))
  ]


def available_memory_gib() -> float:
  meminfo = Path("/proc/meminfo")
  if not meminfo.exists():
    return float("inf")
  for line in meminfo.read_text(encoding="ascii").splitlines():
    if line.startswith("MemAvailable:"):
      return int(line.split()[1]) / (1024 * 1024)
  return float("inf")


def terminal_checkpoint(path: Path) -> str | None:
  if not path.exists():
    return None
  try:
    status = json.loads(path.read_text(encoding="utf-8")).get("status")
  except (OSError, ValueError):
    return None
  return status if status in {"sat", "unsat"} else None


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--workers", type=int, default=16)
  parser.add_argument(
    "--backend", choices=("scipy", "gurobi"), default="scipy"
  )
  parser.add_argument(
    "--campaign",
    choices=(
      "baseline",
      "prime-frontier",
      "prime-patterns",
      "prime-pattern-correction",
      "power2-frontier",
      "n81-geometry",
    ),
    default="baseline",
  )
  parser.add_argument("--minimum-available-memory-gb", type=float, default=96)
  parser.add_argument("--poll-seconds", type=float, default=5)
  parser.add_argument(
    "--job-hard-timeout",
    type=float,
    default=2100,
    help="parent-enforced wall limit including verification/recovery",
  )
  args = parser.parse_args()
  if args.workers < 1:
    parser.error("--workers must be positive")
  if args.job_hard_timeout <= 0:
    parser.error("--job-hard-timeout must be positive")

  (ROOT / "logs").mkdir(parents=True, exist_ok=True)
  (ROOT / "checkpoints").mkdir(parents=True, exist_ok=True)
  environment = os.environ.copy()
  environment.update({
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "HIGHS_THREADS": "1",
  })
  pending = []
  campaign_jobs = {
    "baseline": jobs,
    "prime-frontier": prime_frontier_jobs,
    "prime-patterns": prime_pattern_jobs,
    "prime-pattern-correction": prime_pattern_correction_jobs,
    "power2-frontier": power_two_frontier_jobs,
    "n81-geometry": n81_geometry_jobs,
  }[args.campaign](args.backend)
  for job in campaign_jobs:
    status = terminal_checkpoint(job[2])
    if status is None:
      pending.append(job)
    else:
      print(json.dumps({
        "event": "skip-terminal", "job": job[0], "status": status
      }), flush=True)

  running = {}
  counts = {"sat": 0, "unsat": 0, "other": 0, "failed": 0}
  while pending or running:
    while (
      pending
      and len(running) < args.workers
      and available_memory_gib() >= args.minimum_available_memory_gb
    ):
      name, command, checkpoint = pending.pop(0)
      log_path = ROOT / "logs" / f"{name}.log"
      log = log_path.open("ab", buffering=0)
      process = subprocess.Popen(
        command,
        cwd=ROOT,
        env=environment,
        stdout=log,
        stderr=subprocess.STDOUT,
      )
      running[process] = (name, checkpoint, log, time.monotonic())
      print(json.dumps({
        "event": "start",
        "job": name,
        "pid": process.pid,
        "running": len(running),
        "pending": len(pending),
        "available_memory_gb": round(available_memory_gib(), 1),
      }), flush=True)

    if not running:
      time.sleep(args.poll_seconds)
      continue
    time.sleep(args.poll_seconds)
    for process, (name, _checkpoint, _log, started) in tuple(
        running.items()
    ):
      if (
        process.poll() is None
        and time.monotonic() - started > args.job_hard_timeout
      ):
        process.terminate()
        try:
          process.wait(timeout=10)
        except subprocess.TimeoutExpired:
          process.kill()
        print(json.dumps({
          "event": "hard-timeout",
          "job": name,
          "seconds": round(time.monotonic() - started, 1),
        }), flush=True)
    done = [
      process for process in running if process.poll() is not None
    ]
    for process in done:
      name, checkpoint, log, _started = running.pop(process)
      log.close()
      status = terminal_checkpoint(checkpoint)
      if process.returncode:
        outcome = "failed"
      elif status in {"sat", "unsat"}:
        outcome = status
      else:
        outcome = "other"
      counts[outcome] += 1
      print(json.dumps({
        "event": "finish",
        "job": name,
        "returncode": process.returncode,
        "status": status or "nonterminal",
        "running": len(running),
        "pending": len(pending),
        "counts": counts,
      }), flush=True)

  summary = {
    "backend": args.backend,
    "campaign": args.campaign,
    "jobs": len(campaign_jobs),
    "counts": counts,
    "completed_at": time.time(),
  }
  summary_path = ROOT / (
    f"campaign-summary-{args.campaign}-{args.backend}.json"
  )
  temporary = summary_path.with_suffix(".json.tmp")
  temporary.write_text(
    json.dumps(summary, indent=2) + "\n", encoding="utf-8"
  )
  temporary.replace(summary_path)
  print(json.dumps(summary), flush=True)


if __name__ == "__main__":
  main()
