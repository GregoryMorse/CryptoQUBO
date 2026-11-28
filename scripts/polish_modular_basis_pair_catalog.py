#!/usr/bin/env python3
"""Lexicographically polish verified SAT rows from a basis-pair catalog."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.scan_modular_basis_pair_catalog import (
  polish_coefficients,
  qubo_features,
  relation_rows,
)


def record_key(record: dict) -> tuple:
  return (
    record["mode"], int(record["modulus"]), record.get("target"),
    tuple(record["left_basis"]), tuple(record["right_basis"]),
  )


def metrics(coefficients) -> tuple[int, int, int]:
  values = tuple(map(int, coefficients))
  return (
    max(map(abs, values), default=0),
    sum(value != 0 for value in values),
    sum(map(abs, values)),
  )


def fully_polished(record: dict) -> bool:
  polish = record.get("polish") or {}
  return all(polish.get(name) for name in (
    "max_abs_optimal", "support_optimal", "l1_optimal",
  ))


def append(path: Path, record: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  with path.open("a", encoding="utf-8") as stream:
    stream.write(json.dumps(record, separators=(",", ":")) + "\n")
    stream.flush()


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("inputs", nargs="+", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  parser.add_argument("--timeout", type=float, default=30.0)
  parser.add_argument("--coefficient-bound", type=int, default=1_048_576)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--limit", type=int)
  parser.add_argument("--shards", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  args = parser.parse_args()
  if args.shards <= 0 or not 0 <= args.shard_index < args.shards:
    parser.error("invalid shard selection")

  records = {}
  completed = set()
  paths = list(args.inputs)
  if args.output.exists() and args.output not in paths:
    # A partial result is a useful incumbent, not a completed job.  Include
    # prior output in the candidate pool so longer retries warm-start from the
    # best certificate found so far.
    paths.append(args.output)
  for path in paths:
    for line in path.read_text(encoding="utf-8").splitlines():
      try:
        record = json.loads(line)
      except json.JSONDecodeError:
        continue
      if record.get("status", "sat") != "sat" or not record.get("coefficients"):
        continue
      key = record_key(record)
      if fully_polished(record):
        completed.add(key)
      candidate_rank = (
        metrics(record["coefficients"]),
        0 if fully_polished(record) else 1,
      )
      incumbent_rank = (
        metrics(records[key]["coefficients"]),
        0 if fully_polished(records[key]) else 1,
      ) if key in records else None
      if incumbent_rank is None or candidate_rank < incumbent_rank:
        records[key] = record

  try:
    import gurobipy as gp
    env = gp.Env(empty=True)
    env.setParam("OutputFlag", 0)
    env.start()
  except ImportError as error:
    raise SystemExit("gurobipy is required") from error

  caches = {}
  processed = 0
  try:
    for ordinal, (key, record) in enumerate(sorted(records.items())):
      if ordinal % args.shards != args.shard_index:
        continue
      if key in completed:
        continue
      if args.limit is not None and processed >= args.limit:
        break
      left = tuple(record["left_basis"])
      right = tuple(record["right_basis"])
      variable_count = len(left) + len(right)
      if variable_count not in caches:
        words = np.arange(1 << variable_count, dtype=np.uint64)
        shifts = np.arange(variable_count, dtype=np.uint64)
        bits = ((words[:, None] >> shifts[None, :]) & 1).astype(np.int8)
        caches[variable_count] = bits, qubo_features(bits)
      bits, features = caches[variable_count]
      valid_rows, groups = relation_rows(
        int(record["modulus"]), left, right, record["mode"],
        int(record.get("target") or 0), bits,
      )
      original = tuple(map(int, record["coefficients"]))
      polished, polish = polish_coefficients(
        env, features, valid_rows, groups, original,
        max(args.coefficient_bound, max(map(abs, original), default=0)),
        args.timeout, args.seed + ordinal,
      )
      result = dict(record)
      result.update({
        "coefficients": polished,
        "max_abs_coefficient": max(map(abs, polished), default=0),
        "nonzero_coefficients": sum(value != 0 for value in polished),
        "coefficient_l1": sum(map(abs, polished)),
        "polished": polish["attempted"],
        "polish": polish,
        "polish_quality_before": metrics(original),
        "polish_quality_after": metrics(polished),
      })
      append(args.output, result)
      completed.add(key)
      processed += 1
      print(json.dumps({
        "modulus": record["modulus"], "mode": record["mode"],
        "target": record.get("target"), "before": metrics(original),
        "after": metrics(polished),
      }), flush=True)
  finally:
    env.dispose()


if __name__ == "__main__":
  main()
