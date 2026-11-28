#!/usr/bin/env python3
"""Expand the learned residual-codebook chart family by exact projections.

Every source chart is projected one coordinate at a time and re-optimized by
the alternating exposure solver.  Successful charts are projected again.
The sweep is resumable and shardable; every SAT record has already passed the
global exhaustive verifier in ``search_residual_latent_codebook.run``.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from types import SimpleNamespace
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_residual_latent_codebook import run  # noqa: E402


def _atomic(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def _arguments(
    target: Path, count: int, seed_record: Path, drop: int,
    timeout: float, seed: int,
) -> SimpleNamespace:
  return SimpleNamespace(
    target=target, method="alternating", auxiliary_count=count,
    seed_states="", seed_record=seed_record, drop_seed_coordinate=drop,
    timeout=timeout, maximum_iterations=20000,
    separation_batch_size=4096, separation_rounds=4,
    perturb_groups=12, top_k=4, stable_separation=False,
    no_minimize_conflicts=False, threads=1, seed=seed,
  )


def sweep(args) -> dict:
  catalog = json.loads(args.catalog.read_text(encoding="utf-8"))
  sources = [
    Path(str(record["source"]).replace("\\", "/"))
    for record in catalog["records"]
    if int(record["auxiliary_count"]) == args.source_count
  ]
  tasks = [
    (source, drop) for source in sources for drop in range(args.source_count)
  ]
  tasks = [task for ordinal, task in enumerate(tasks)
           if ordinal % args.shard_count == args.shard_index]
  started = time.monotonic()
  records: list[dict] = []
  seen: set[tuple[int, ...]] = set()
  stage1_sat = 0
  stage2_sat = 0

  for ordinal, (source, drop) in enumerate(tasks):
    if args.total_timeout and time.monotonic() - started >= args.total_timeout:
      break
    first_path = args.output_dir / (
      f"s{args.shard_index}_p{ordinal}_drop{drop}_a{args.source_count - 1}.json"
    )
    if first_path.exists():
      first = json.loads(first_path.read_text(encoding="utf-8"))
    else:
      first = run(_arguments(
        args.target, args.source_count - 1, source, drop,
        args.per_projection_timeout,
        args.seed_base + args.shard_index * 100000 + ordinal * 100,
      ))
      _atomic(first_path, first)
    if first.get("status") != "sat" or not first.get("verified"):
      continue
    stage1_sat += 1
    first_key = tuple(map(int, first["auxiliary_truth_masks"]))
    if first_key not in seen:
      seen.add(first_key)
      records.append(first)
    if args.source_count - 1 <= args.target_count:
      continue
    for second_drop in range(args.source_count - 1):
      if args.total_timeout and time.monotonic() - started >= args.total_timeout:
        break
      second_path = first_path.with_name(
        first_path.stem + f"_drop{second_drop}_a{args.source_count - 2}.json"
      )
      if second_path.exists():
        second = json.loads(second_path.read_text(encoding="utf-8"))
      else:
        second = run(_arguments(
          args.target, args.source_count - 2, first_path, second_drop,
          args.per_projection_timeout,
          args.seed_base + args.shard_index * 100000
          + ordinal * 100 + second_drop + 1,
        ))
        _atomic(second_path, second)
      if second.get("status") != "sat" or not second.get("verified"):
        continue
      stage2_sat += 1
      key = tuple(map(int, second["auxiliary_truth_masks"]))
      if key not in seen:
        seen.add(key)
        records.append(second)

  return {
    "format": "cryptoqubo.dyadic-residual-codebook-projection-sweep.v1",
    "catalog": str(args.catalog), "target": str(args.target),
    "source_count": args.source_count, "target_count": args.target_count,
    "shard_index": args.shard_index, "shard_count": args.shard_count,
    "task_count": len(tasks), "stage1_sat": stage1_sat,
    "stage2_sat": stage2_sat, "distinct_sat_charts": len(records),
    "elapsed_seconds": time.monotonic() - started,
    "records": records,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--target", type=Path, required=True)
  parser.add_argument("--catalog", type=Path, required=True)
  parser.add_argument("--source-count", type=int, default=5)
  parser.add_argument("--target-count", type=int, default=3)
  parser.add_argument("--per-projection-timeout", type=float, default=30)
  parser.add_argument("--total-timeout", type=float, default=900)
  parser.add_argument("--seed-base", type=int, default=20262000)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--output-dir", type=Path, required=True)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = sweep(args)
  _atomic(args.output, payload)
  print(json.dumps({key: payload[key] for key in (
    "task_count", "stage1_sat", "stage2_sat", "distinct_sat_charts",
    "elapsed_seconds",
  )}))


if __name__ == "__main__":
  main()
