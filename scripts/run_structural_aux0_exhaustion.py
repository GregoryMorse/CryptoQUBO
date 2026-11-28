#!/usr/bin/env python3
"""Exhaust structurally transferred aux=0 complement-radix families.

The first successful width-nine prime searches were not drawn from the
representation-count frontier.  Two modulo-67 certificates instead share

    (1, 1, 1, 3, 3, 8, *, *, *)

and the modulo-59/61 certificates share

    (1, 1, 1, 1, 1, 4, *, *, *).

This campaign exhausts every sorted, gap-free three-weight completion of
those prefixes.  It also adds the closest complete gap-free radices to every
known same-width aux=0 catalog radix.  Each candidate receives short
alternating-LP probes using the seeds that found the two modulo-67
certificates.  A positive result is exactified and exhaustively verified by
``search_complement_modular_qubo.py`` before it reaches a checkpoint.

Negative probes are deliberately reported as ``nonterminal``.  They are
fast discovery failures, not claims that a radix is mathematically UNSAT.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import heapq
import itertools
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from typing import Iterable, Sequence

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import (
  gap_free_subset_sum_bases,
  nearest_gap_free_subset_sum_bases,
)


PYTHON = ROOT / ".venv" / "bin" / "python"
RESEARCH = ROOT / "research_results" / "fixed_modular_qubo"
DEFAULT_RESULTS = RESEARCH / "structural_aux0_exhaustion_20260727"

TRANSFER_PREFIXES = (
  (1, 1, 1, 3, 3, 8),
  (1, 1, 1, 1, 1, 4),
)
CALIBRATED_SEEDS = (10673, 10674)
CALIBRATED_TEMPLATES = (
  (59, (1, 1, 1, 1, 1, 4, 7, 15, 28)),
  (61, (1, 1, 1, 1, 1, 4, 8, 15, 29)),
  (67, (1, 1, 1, 3, 3, 8, 11, 17, 22)),
  (67, (1, 1, 1, 3, 3, 8, 16, 17, 17)),
)


@dataclass(frozen=True)
class SearchKey:
  modulus: int
  target: int


@dataclass(frozen=True)
class Job:
  key: SearchKey
  left_basis: tuple[int, ...]
  right_basis: tuple[int, ...]
  seed: int
  source_modulus: int | None
  checkpoint: Path
  log: Path
  command: tuple[str, ...]


def parse_ints(text: str) -> tuple[int, ...]:
  values = tuple(int(value) for value in text.split(",") if value)
  if not values:
    raise argparse.ArgumentTypeError("the integer list cannot be empty")
  return values


def parse_keys(text: str) -> tuple[SearchKey, ...]:
  result = []
  for item in text.split(","):
    if not item:
      continue
    try:
      modulus_text, target_text = item.split(":", 1)
      modulus, target = int(modulus_text), int(target_text)
    except ValueError as error:
      raise argparse.ArgumentTypeError(
        "keys must be comma-separated modulus:target pairs"
      ) from error
    if modulus < 2:
      raise argparse.ArgumentTypeError("key moduli must be at least two")
    result.append(SearchKey(modulus, target % modulus))
  if not result:
    raise argparse.ArgumentTypeError("the key list cannot be empty")
  return tuple(result)


def is_gap_free(basis: Sequence[int]) -> bool:
  total = 0
  for weight in basis:
    if weight < 1 or weight > total + 1:
      return False
    total += weight
  return True


def prefix_completions(
    modulus: int,
    prefix: Sequence[int],
    *,
    width: int = 9,
) -> tuple[tuple[int, ...], ...]:
  """Enumerate every sorted gap-free completion of ``prefix``."""
  prefix = tuple(prefix)
  missing = width - len(prefix)
  remaining = modulus - sum(prefix)
  if missing < 0 or remaining < missing:
    return ()

  result: list[tuple[int, ...]] = []

  def visit(
      partial: tuple[int, ...],
      slots: int,
      residue: int,
      minimum: int,
  ) -> None:
    if slots == 0:
      if residue == 0 and is_gap_free(partial):
        result.append(partial)
      return
    maximum = residue // slots
    gap_limit = sum(partial) + 1
    for weight in range(minimum, min(maximum, gap_limit) + 1):
      visit(partial + (weight,), slots - 1, residue - weight, weight)

  visit(prefix, missing, remaining, prefix[-1] if prefix else 1)
  return tuple(result)


def scaled_distance(
    basis: Sequence[int],
    source_basis: Sequence[int],
    source_modulus: int,
    target_modulus: int,
) -> int:
  """Integer L1 distance after scaling a catalog radix to the target."""
  return sum(
    abs(int(weight) * source_modulus - int(source) * target_modulus)
    for weight, source in zip(basis, source_basis)
  )


def catalog_templates(width: int) -> tuple[
    tuple[int, tuple[int, ...]], ...
]:
  """Return distinct aux=0 fixed-product catalog radix sides."""
  templates = set()
  for (modulus, _target, square), entry in load_modular_cache().items():
    if square or entry[7]:
      continue
    left = tuple(map(int, entry[2]))
    right = tuple(map(int, entry[3]))
    if len(left) == width:
      templates.add((int(modulus), left))
    if len(right) == width:
      templates.add((int(modulus), right))
  return tuple(sorted(templates))


def nearest_catalog_radices(
    modulus: int,
    *,
    width: int = 9,
    per_template: int = 32,
    bases: Sequence[tuple[int, ...]] | None = None,
) -> tuple[tuple[int, ...], ...]:
  """Return the exact closest catalog deformations.

  When no shared exhaustive basis list is supplied, an admissible best-first
  search obtains each template's nearest bases directly.  The exhaustive path
  remains available for callers that already materialized the bases for a
  separate geometry calculation.
  """
  templates = catalog_templates(width)
  if bases is None:
    ordered = []
    seen = set()
    for source_modulus, source_basis in templates:
      for basis in nearest_gap_free_subset_sum_bases(
          modulus,
          width,
          source_basis,
          source_scale=source_modulus,
          target_scale=modulus,
          limit=per_template,
      ):
        if basis in seen:
          continue
        seen.add(basis)
        ordered.append((
          scaled_distance(
            basis, source_basis, source_modulus, modulus
          ),
          source_modulus,
          basis,
        ))
    ordered.sort()
    return tuple(basis for _distance, _source, basis in ordered)
  retained: list[
    list[tuple[int, tuple[int, ...]]]
  ] = [[] for _template in templates]
  if bases is None:
    bases = tuple(gap_free_subset_sum_bases(modulus, width))
  for basis in bases:
    for index, (source_modulus, source_basis) in enumerate(templates):
      distance = scaled_distance(
        basis, source_basis, source_modulus, modulus
      )
      item = (-distance, tuple(basis))
      heap = retained[index]
      if len(heap) < per_template:
        heapq.heappush(heap, item)
      elif item > heap[0]:
        heapq.heapreplace(heap, item)
  ordered = []
  seen = set()
  for template, heap in zip(templates, retained):
    source_modulus, source_basis = template
    for _negative_distance, basis in sorted(heap, reverse=True):
      if basis in seen:
        continue
      seen.add(basis)
      ordered.append((
        scaled_distance(
          basis, source_basis, source_modulus, modulus
        ),
        source_modulus,
        basis,
      ))
  ordered.sort()
  return tuple(basis for _distance, _source, basis in ordered)


def split_basis(basis: Sequence[int]) -> tuple[tuple[int, ...], ...]:
  """Return every gap-free radix obtained by splitting one weight in two.

  Splitting preserves the total represented interval while adding only one
  semantic variable.  It is therefore the most conservative width expansion
  available to an aux=0 search.
  """
  basis = tuple(map(int, basis))
  refinements = set()
  for index, weight in enumerate(basis):
    for first in range(1, weight // 2 + 1):
      candidate = tuple(sorted(
        (*basis[:index], *basis[index + 1:], first, weight - first)
      ))
      if is_gap_free(candidate):
        refinements.add(candidate)
  return tuple(sorted(refinements))


def refined_catalog_radices(
    modulus: int,
    *,
    width: int,
    per_template: int = 8,
) -> tuple[tuple[int, ...], ...]:
  """Split the closest width-minus-one catalog deformations.

  The coarse radix is first transferred to the requested modulus, then each
  of its weights is split.  This retains the successful catalog geometry
  while paying exactly two additional operand variables.
  """
  if width < 2 or per_template < 1:
    return ()
  coarse = nearest_catalog_radices(
    modulus,
    width=width - 1,
    per_template=per_template,
  )
  result = []
  seen = set()
  for basis in coarse:
    for candidate in split_basis(basis):
      if candidate not in seen:
        seen.add(candidate)
        result.append(candidate)
  return tuple(result)


def ground_state_geometry_radices(
    modulus: int,
    *,
    target: int = 1,
    width: int = 9,
    per_source: int = 32,
    bases: Sequence[tuple[int, ...]] | None = None,
) -> tuple[tuple[int, ...], ...]:
  """Rank radices by preservation of exact catalog ground-state rows.

  A source QUBO's zero rows are substantially more informative than residue
  representation counts.  Reinterpreting those same raw words under a target
  radix gives a cheap certificate-proximity score: the number that already
  satisfy the new modular product.  This remains a heuristic because the
  target QUBO may move or replace every source zero.
  """
  if per_source < 1:
    raise ValueError("per-source geometry count must be positive")
  if bases is None:
    bases = tuple(gap_free_subset_sum_bases(modulus, width))
  if not bases:
    return ()
  basis_matrix = np.asarray(bases, dtype=np.int64)
  candidates = []
  for (source_modulus, source_target, square), entry in (
      load_modular_cache().items()
  ):
    if (
        square
        or source_target != 1
        or entry[7]
        or int(entry[0]) != width
        or int(entry[1]) != width
    ):
      continue
    encoded = tuple(entry[5])
    if not encoded:
      continue
    zero_rows = np.asarray([
      (
        *((int(left) >> bit) & 1 for bit in range(width)),
        *((int(right) >> bit) & 1 for bit in range(width)),
      )
      for left, right, _auxiliary in encoded
    ], dtype=np.int64)
    left = basis_matrix @ zero_rows[:, :width].T % modulus
    right = basis_matrix @ zero_rows[:, width:].T % modulus
    scores = np.count_nonzero(
      left * right % modulus == target % modulus, axis=1
    )
    count = min(per_source, len(bases))
    top = np.argpartition(scores, -count)[-count:]
    top = sorted(
      map(int, top),
      key=lambda index: (
        -int(scores[index]),
        scaled_distance(
          bases[index], entry[2], source_modulus, modulus
        ),
        bases[index],
      ),
    )
    for index in top:
      candidates.append((
        -int(scores[index]) / len(encoded),
        -int(scores[index]),
        source_modulus,
        bases[index],
      ))
  candidates.sort()
  result = []
  seen = set()
  for _fraction, _score, _source, basis in candidates:
    if basis not in seen:
      seen.add(basis)
      result.append(basis)
  return tuple(result)


def candidate_radices(
    modulus: int,
    *,
    target: int = 1,
    width: int = 9,
    nearest_per_template: int = 32,
    refinements_per_template: int = 8,
    geometry_per_source: int = 0,
    geometry_first: bool = False,
    limit: int | None = None,
) -> tuple[tuple[int, ...], ...]:
  """Return radix refinements, structural families, and deformations."""
  templates = catalog_templates(width)
  all_bases = (
    tuple(gap_free_subset_sum_bases(modulus, width))
    if geometry_per_source else None
  )
  geometry = (
    ground_state_geometry_radices(
      modulus,
      target=target,
      width=width,
      per_source=geometry_per_source,
      bases=all_bases,
    )
    if geometry_per_source else ()
  )
  structural = set()
  seen = set()
  for prefix in TRANSFER_PREFIXES:
    for basis in prefix_completions(modulus, prefix, width=width):
      structural.add(basis)
  structural_ordered = sorted(
    structural,
    key=lambda basis: (
      min(
        scaled_distance(basis, template, source_modulus, modulus)
        for source_modulus, template in CALIBRATED_TEMPLATES
      ),
      basis,
    ),
  )
  refined = refined_catalog_radices(
    modulus,
    width=width,
    per_template=refinements_per_template,
  )
  ordered = list(refined)
  seen.update(ordered)
  if geometry_first:
    ordered = list(dict.fromkeys((*geometry, *ordered)))
    seen.update(ordered)
  for basis in structural_ordered:
    if basis not in seen:
      seen.add(basis)
      ordered.append(basis)
  if templates:
    for basis in nearest_catalog_radices(
        modulus,
        width=width,
        per_template=nearest_per_template,
        bases=all_bases,
    ):
      if basis not in seen:
        seen.add(basis)
        ordered.append(basis)
  if not geometry_first:
    for basis in geometry:
      if basis not in seen:
        seen.add(basis)
        ordered.append(basis)
  if limit is not None:
    ordered = ordered[:limit]
  return tuple(ordered)


def round_robin(groups: Sequence[Sequence[Job]]) -> list[Job]:
  """Interleave keys so every requested residue class gets early probes."""
  jobs = []
  for row in itertools.zip_longest(*groups):
    jobs.extend(job for job in row if job is not None)
  return jobs


def candidate_radix_pairs(
    radices: Sequence[tuple[int, ...]],
    *,
    asymmetric_neighbors: int = 0,
    asymmetric_only: bool = False,
) -> tuple[tuple[tuple[int, ...], tuple[int, ...]], ...]:
  """Pair nearby ranked radices without testing swapped duplicates.

  Multiplication is symmetric under exchanging its operands, so ``(L, R)``
  and ``(R, L)`` have identical feasibility and structural cost.  Nearby
  candidates tend to be deformations of the same successful catalog
  geometry; pairing them covers a useful asymmetric frontier without taking
  the quadratic Cartesian product.
  """
  if asymmetric_neighbors < 0:
    raise ValueError("asymmetric neighbor count cannot be negative")
  ordered = tuple(map(tuple, radices))
  pairs = []
  seen = set()
  if not asymmetric_only:
    for basis in ordered:
      pair = (basis, basis)
      seen.add(pair)
      pairs.append(pair)
  if len(ordered) < 2:
    return tuple(pairs)
  for index, left in enumerate(ordered):
    for offset in range(1, min(asymmetric_neighbors, len(ordered)-1) + 1):
      right = ordered[(index + offset) % len(ordered)]
      if left == right:
        continue
      pair = tuple(sorted((left, right)))
      if pair in seen:
        continue
      seen.add(pair)
      pairs.append(pair)
  return tuple(pairs)


def memory_gib() -> tuple[float, float]:
  """Return total and currently available GiB on Linux."""
  values = {}
  try:
    for line in Path("/proc/meminfo").read_text().splitlines():
      key, raw = line.split(":", 1)
      values[key] = int(raw.split()[0]) / 1024**2
  except (OSError, ValueError, IndexError):
    return float("inf"), float("inf")
  return values["MemTotal"], values["MemAvailable"]


def checkpoint_status(path: Path) -> str | None:
  try:
    payload = json.loads(path.read_text(encoding="utf-8"))
  except (OSError, json.JSONDecodeError):
    return None
  status = payload.get("status")
  return status if isinstance(status, str) else None


def make_job(
    key: SearchKey,
    left_basis: tuple[int, ...],
    right_basis: tuple[int, ...],
    seed: int,
    source_modulus: int | None,
    *,
    timeout: int,
    steps: int,
    threads: int,
    lp_backend: str,
    soft_memory_limit_gb: float,
    results: Path,
) -> Job:
  left_radix = "-".join(map(str, left_basis))
  right_radix = "-".join(map(str, right_basis))
  source = "random" if source_modulus is None else f"source{source_modulus}"
  radix = (
    f"b{left_radix}"
    if left_basis == right_basis else
    f"l{left_radix}-r{right_radix}"
  )
  name = f"n{key.modulus}-k{key.target}-{radix}-s{seed}-{source}"
  checkpoint = ROOT / "checkpoints" / "structural_aux0" / f"{name}.json"
  log = results / f"{name}.log"
  command = [
    str(PYTHON),
    "scripts/search_complement_modular_qubo.py",
    str(key.modulus),
    "--target", str(key.target),
    "--left-basis", ",".join(map(str, left_basis)),
    "--right-basis", ",".join(map(str, right_basis)),
    "--alternating-lp",
    "--lp-backend", lp_backend,
    "--threads", str(threads),
    "--soft-memory-limit-gb", str(soft_memory_limit_gb),
    "--restarts", "1",
    "--steps", str(steps),
    "--separation-batch", "256",
    "--timeout", str(timeout),
    "--seed", str(seed),
    "--checkpoint", str(checkpoint),
  ]
  if source_modulus is not None:
    command.extend((
      "--initial-source-modulus", str(source_modulus),
      "--initial-source-target", "1",
    ))
  return Job(
    key, left_basis, right_basis, seed, source_modulus,
    checkpoint, log, tuple(command)
  )


def result_record(job: Job, returncode: int | None) -> dict[str, object]:
  payload = {}
  try:
    payload = json.loads(job.checkpoint.read_text(encoding="utf-8"))
  except (OSError, json.JSONDecodeError):
    pass
  diagnostic = payload.get("diagnostic") or {}
  return {
    "modulus": job.key.modulus,
    "target": job.key.target,
    "left_basis": list(job.left_basis),
    "right_basis": list(job.right_basis),
    "seed": job.seed,
    "source_modulus": job.source_modulus,
    "status": payload.get("status", "process_failure"),
    "normalized_margin": payload.get("normalized_margin"),
    "best_score": diagnostic.get("score"),
    "step": diagnostic.get("step"),
    "returncode": returncode,
    "checkpoint": job.checkpoint.relative_to(ROOT).as_posix(),
  }


def save_manifest(
    path: Path,
    *,
    jobs: int,
    pending: int,
    running: Iterable[Job],
    records: Sequence[dict[str, object]],
) -> None:
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps({
    "search": "structural-aux0-exhaustion",
    "jobs": jobs,
    "pending": pending,
    "running": [
      {
        "modulus": job.key.modulus,
        "target": job.key.target,
        "left_basis": list(job.left_basis),
        "right_basis": list(job.right_basis),
        "seed": job.seed,
        "source_modulus": job.source_modulus,
      }
      for job in running
    ],
    "counts": {
      status: sum(record["status"] == status for record in records)
      for status in sorted({str(record["status"]) for record in records})
    },
    "completed": list(records),
    "updated_at": time.time(),
  }, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--moduli", type=parse_ints, default=(71, 73, 79, 83))
  parser.add_argument("--targets", type=parse_ints, default=(1,))
  parser.add_argument(
    "--keys",
    type=parse_keys,
    help=(
      "explicit comma-separated modulus:target pairs; overrides the "
      "Cartesian product of --moduli and --targets"
    ),
  )
  parser.add_argument("--seeds", type=parse_ints, default=CALIBRATED_SEEDS)
  parser.add_argument("--width", type=int, default=9)
  parser.add_argument("--nearest-per-template", type=int, default=32)
  parser.add_argument("--refinements-per-template", type=int, default=8)
  parser.add_argument("--geometry-per-source", type=int, default=0)
  parser.add_argument("--geometry-first", action="store_true")
  parser.add_argument("--limit-per-key", type=int, default=192)
  parser.add_argument(
    "--asymmetric-neighbors",
    type=int,
    default=0,
    help=(
      "pair each ranked radix with this many nearby radices in addition "
      "to symmetric probes"
    ),
  )
  parser.add_argument(
    "--asymmetric-only",
    action="store_true",
    help="omit symmetric probes and run only nearby unequal radix pairs",
  )
  parser.add_argument("--workers", type=int, default=20)
  parser.add_argument("--threads-per-worker", type=int, default=4)
  parser.add_argument(
    "--lp-backend",
    choices=("gurobi", "scipy"),
    default="gurobi",
  )
  parser.add_argument("--timeout", type=int, default=150)
  parser.add_argument("--steps", type=int, default=12)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=4.0)
  parser.add_argument("--job-memory-gb", type=float, default=4.5)
  parser.add_argument("--maximum-memory-fraction", type=float, default=0.48)
  parser.add_argument("--poll-seconds", type=float, default=1.0)
  parser.add_argument("--results", type=Path, default=DEFAULT_RESULTS)
  parser.add_argument(
    "--source-warm-starts",
    type=parse_ints,
    default=(),
    help="optional same-width catalog sources in addition to random probes",
  )
  parser.add_argument(
    "--keep-searching-after-sat",
    action="store_true",
    help="do not suppress pending jobs for a key after its first SAT result",
  )
  args = parser.parse_args()
  if args.width < 1 or args.limit_per_key < 1:
    parser.error("width and per-key limit must be positive")
  if args.asymmetric_neighbors < 0:
    parser.error("asymmetric neighbor count cannot be negative")
  if args.asymmetric_only and args.asymmetric_neighbors < 1:
    parser.error("--asymmetric-only requires --asymmetric-neighbors")
  if args.workers < 1 or args.threads_per_worker < 1:
    parser.error("worker and thread counts must be positive")
  if args.timeout < 1 or args.steps < 1:
    parser.error("timeout and steps must be positive")
  if not 0 < args.maximum_memory_fraction <= 0.5:
    parser.error("maximum memory fraction must be in (0, 0.5]")

  results = args.results
  if not results.is_absolute():
    results = ROOT / results
  results.mkdir(parents=True, exist_ok=True)
  (ROOT / "checkpoints" / "structural_aux0").mkdir(
    parents=True, exist_ok=True
  )
  keys = args.keys or tuple(
    SearchKey(modulus, target % modulus)
    for modulus in args.moduli for target in args.targets
  )
  job_groups = []
  radix_cache = {}
  for key in keys:
    radix_key = (
      key.modulus,
      key.target if args.geometry_per_source else None,
    )
    if radix_key not in radix_cache:
      radix_cache[radix_key] = candidate_radices(
        key.modulus,
        target=key.target,
        width=args.width,
        nearest_per_template=args.nearest_per_template,
        refinements_per_template=args.refinements_per_template,
        geometry_per_source=args.geometry_per_source,
        geometry_first=args.geometry_first,
        limit=args.limit_per_key,
      )
    radix_pairs = candidate_radix_pairs(
      radix_cache[radix_key],
      asymmetric_neighbors=args.asymmetric_neighbors,
      asymmetric_only=args.asymmetric_only,
    )
    key_jobs = []
    for left_basis, right_basis in radix_pairs:
      for seed in args.seeds:
        key_jobs.append(make_job(
          key, left_basis, right_basis, seed, None,
          timeout=args.timeout,
          steps=args.steps,
          threads=args.threads_per_worker,
          lp_backend=args.lp_backend,
          soft_memory_limit_gb=args.soft_memory_limit_gb,
          results=results,
        ))
      for source in args.source_warm_starts:
        key_jobs.append(make_job(
          key, left_basis, right_basis, args.seeds[0], source,
          timeout=args.timeout,
          steps=args.steps,
          threads=args.threads_per_worker,
          lp_backend=args.lp_backend,
          soft_memory_limit_gb=args.soft_memory_limit_gb,
          results=results,
        ))
    job_groups.append(key_jobs)
  jobs = round_robin(job_groups)

  # Resume safely: verified SAT suppresses its remaining key by default;
  # completed negative probes are not repeated.
  solved = {
    job.key for job in jobs if checkpoint_status(job.checkpoint) == "sat"
  }
  pending = [
    job for job in jobs
    if checkpoint_status(job.checkpoint) is None
    and (
      args.keep_searching_after_sat or job.key not in solved
    )
  ]
  records = [
    result_record(job, 0) for job in jobs
    if checkpoint_status(job.checkpoint) is not None
  ]
  running: dict[subprocess.Popen, tuple[Job, object]] = {}
  manifest = results / "manifest.json"
  total_jobs = len(jobs)
  environment = os.environ.copy()
  environment.update({
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
  })

  while pending or running:
    total_memory, available_memory = memory_gib()
    used_memory = total_memory - available_memory
    memory_ceiling = total_memory * args.maximum_memory_fraction
    while pending and len(running) < args.workers:
      job = pending[0]
      if not args.keep_searching_after_sat and job.key in solved:
        pending.pop(0)
        continue
      if used_memory + args.job_memory_gb > memory_ceiling:
        break
      pending.pop(0)
      stream = job.log.open("ab")
      process = subprocess.Popen(
        job.command,
        cwd=ROOT,
        env=environment,
        stdout=stream,
        stderr=subprocess.STDOUT,
      )
      running[process] = (job, stream)
      used_memory += args.job_memory_gb
      print(json.dumps({
        "event": "start",
        "pid": process.pid,
        "modulus": job.key.modulus,
        "target": job.key.target,
        "left_basis": job.left_basis,
        "right_basis": job.right_basis,
        "seed": job.seed,
        "source_modulus": job.source_modulus,
        "running": len(running),
        "pending": len(pending),
        "available_memory_gb": available_memory,
      }), flush=True)

    completed_any = False
    for process, (job, stream) in tuple(running.items()):
      returncode = process.poll()
      if returncode is None:
        continue
      completed_any = True
      stream.close()
      del running[process]
      record = result_record(job, returncode)
      records.append(record)
      if record["status"] == "sat":
        solved.add(job.key)
      print(json.dumps({
        "event": "finish",
        **record,
        "running": len(running),
        "pending": len(pending),
      }), flush=True)

    save_manifest(
      manifest,
      jobs=total_jobs,
      pending=len(pending),
      running=(job for job, _stream in running.values()),
      records=records,
    )
    if not completed_any:
      time.sleep(args.poll_seconds)

  print(json.dumps({
    "event": "complete",
    "jobs": total_jobs,
    "completed": len(records),
    "solved": [
      {"modulus": key.modulus, "target": key.target}
      for key in sorted(solved, key=lambda key: (key.modulus, key.target))
    ],
  }), flush=True)


if __name__ == "__main__":
  main()
