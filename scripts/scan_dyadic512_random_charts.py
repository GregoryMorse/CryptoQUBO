#!/usr/bin/env python3
"""Parallel fixed-chart feasibility portfolio over explicit modular radix bases."""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from math import gcd
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  verify_existential_modular_multiplication_qubo,
)
from scripts.search_alternating_full_modular_qubo import (
  flat_to_modular_coefficients,
  truth_table,
)
from scripts.search_parent_grammar_feasibility_first import (
  continuous_fixed_chart,
)


BITS = None
FEATURES = None
LAST_SEMANTIC_KEY = None
LAST_SEMANTICS = None


def atomic_json(path: Path, payload) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def semantic_groups(modulus, left, right):
  split = len(left)
  left_values = (BITS[:, :split] @ np.asarray(left, dtype=np.int64)) % modulus
  right_values = (BITS[:, split:] @ np.asarray(right, dtype=np.int64)) % modulus
  margins = np.ones(len(BITS), dtype=np.float64)
  valid_rows = np.flatnonzero((left_values * right_values) % modulus == 1)
  margins[valid_rows] = 0.0
  valid_left = left_values[valid_rows]
  groups = []
  for residue in range(modulus):
    if gcd(residue, modulus) != 1:
      continue
    group = valid_rows[valid_left == residue]
    if not len(group):
      raise ValueError("radix pair misses a unit inverse semantic")
    groups.append(group)
  return margins, tuple(groups)


def solve_task(task):
  global LAST_SEMANTIC_KEY, LAST_SEMANTICS
  pair_index, chart_index, modulus, left, right, timeout, seed = task
  semantic_key = (modulus, left, right)
  if semantic_key != LAST_SEMANTIC_KEY:
    LAST_SEMANTIC_KEY = semantic_key
    LAST_SEMANTICS = semantic_groups(modulus, left, right)
  margins, groups = LAST_SEMANTICS
  if chart_index == 0:
    scores = BITS.sum(axis=1, dtype=np.int64)
    chart = "minimum_hamming"
  elif chart_index == 1:
    scores = -BITS.sum(axis=1, dtype=np.int64)
    chart = "maximum_hamming"
  elif chart_index == 2:
    scores = np.arange(len(BITS), dtype=np.int64)
    chart = "lexicographic"
  elif chart_index == 3:
    scores = -np.arange(len(BITS), dtype=np.int64)
    chart = "reverse_lexicographic"
  else:
    rng = np.random.default_rng(seed + 1000003 * pair_index + chart_index)
    weights = rng.integers(-128, 129, size=BITS.shape[1])
    weights[weights == 0] = 1
    scores = BITS @ weights
    chart = f"signed_linear_{chart_index - 4}"
  selected = tuple(
    int(group[int(np.argmin(scores[group]))]) for group in groups
  )
  flat, report = continuous_fixed_chart(
    FEATURES, margins, selected, bound=0, timeout=timeout,
    threads=1,
    seed=(seed + 2000003 * pair_index + chart_index) % 2_000_000_000,
  )
  record = {
    "pair_index": pair_index, "chart_index": chart_index,
    "chart": chart, "status": report["status"],
    "left_basis": list(left), "right_basis": list(right),
    "report": report,
  }
  if flat is None:
    return record
  problem = ExistentialModularMultiplicationProblem(
    modulus, 1, tuple(left), tuple(right), _coverage_proved=True,
  )
  coefficients = flat_to_modular_coefficients(flat, problem.n, 0)
  verified, message, witnesses = verify_existential_modular_multiplication_qubo(
    problem, coefficients, 0,
  )
  if not verified:
    record["status"] = "verification_failed"
    record["message"] = message
    return record
  record["status"] = "sat"
  record["certificate"] = {
    "status": "sat", "modulus": modulus, "target": 1,
    "left_basis": list(left), "right_basis": list(right),
    "auxiliary_bits": 0, "selected_rows": list(selected),
    "coefficients": list(coefficients), "zero_witnesses": witnesses,
    "max_abs_coefficient": max(map(abs, coefficients), default=0),
    "nnz": sum(value != 0 for value in coefficients),
    "l1": sum(map(abs, coefficients)),
  }
  return record


def solve_batch(tasks):
  return [solve_task(task) for task in tasks]


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--modulus", type=int, default=512)
  parser.add_argument("--left-bases", type=Path, required=True)
  parser.add_argument("--right-bases", type=Path, required=True)
  parser.add_argument("--pairs", type=int, default=64)
  parser.add_argument("--charts", type=int, default=32)
  parser.add_argument("--workers", type=int, default=32)
  parser.add_argument("--timeout", type=float, default=5.0)
  parser.add_argument(
    "--task-batch", type=int, default=1,
    help="consecutive pair/chart tasks per worker submission",
  )
  parser.add_argument("--seed", type=int, default=512019)
  parser.add_argument(
    "--compact", action="store_true",
    help="store compact [pair,chart,status] rows and checkpoint in batches",
  )
  parser.add_argument(
    "--retry-file", type=Path,
    help="rerun only UNKNOWN pair/chart keys from a prior result",
  )
  parser.add_argument(
    "--skip-file", type=Path,
    help="skip every pair/chart key recorded in a prior result",
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  left = [tuple(map(int, row)) for row in json.loads(args.left_bases.read_text())]
  right = [tuple(map(int, row)) for row in json.loads(args.right_bases.read_text())]
  # A cyclic Latin traversal spreads a small pair budget over both operand
  # families without confusing the ordering with a feasibility theorem.
  pairs = []
  seen = set()
  for offset in range(max(len(left), len(right))):
    for index in range(max(len(left), len(right))):
      pair = (left[index % len(left)], right[(index + offset) % len(right)])
      if pair not in seen:
        seen.add(pair)
        pairs.append(pair)
      if len(pairs) >= args.pairs:
        break
    if len(pairs) >= args.pairs:
      break

  global BITS, FEATURES
  dummy = ExistentialModularMultiplicationProblem(
    args.modulus, 1, pairs[0][0], pairs[0][1], _coverage_proved=True,
  )
  BITS, FEATURES, _margins, _semantics, _groups = truth_table(dummy)
  tasks = [
    (
      pair_index, chart_index, args.modulus, pair[0], pair[1],
      args.timeout, args.seed,
    )
    for pair_index, pair in enumerate(pairs)
    for chart_index in range(args.charts)
  ]
  def prior_record(record):
    if isinstance(record, list):
      return int(record[0]), int(record[1]), str(record[2])
    return (
      int(record["pair_index"]), int(record["chart_index"]),
      str(record["status"]),
    )

  if args.retry_file:
    prior = json.loads(args.retry_file.read_text(encoding="utf-8"))
    wanted = {
      (pair, chart)
      for pair, chart, status in map(prior_record, prior.get("records", ()))
      if status == "unknown"
    }
    tasks = [task for task in tasks if (task[0], task[1]) in wanted]
  if args.skip_file:
    prior = json.loads(args.skip_file.read_text(encoding="utf-8"))
    completed = {
      (pair, chart)
      for pair, chart, _status in map(
        prior_record, prior.get("records", ()),
      )
    }
    tasks = [task for task in tasks if (task[0], task[1]) not in completed]
  records = []
  counts = Counter()
  started = time.monotonic()
  batches = [
    tasks[index:index + args.task_batch]
    for index in range(0, len(tasks), args.task_batch)
  ]
  with ProcessPoolExecutor(max_workers=args.workers) as executor:
    futures = [executor.submit(solve_batch, batch) for batch in batches]
    for future in as_completed(futures):
      stop = False
      for record in future.result():
        records.append(
          [record["pair_index"], record["chart_index"], record["status"]]
          if args.compact and record["status"] != "sat" else record
        )
        counts[record["status"]] += 1
        if record["status"] == "sat":
          stop = True
      if (
        not args.compact or stop or len(records) % 1000 < args.task_batch
        or len(records) == len(tasks)
      ):
        atomic_json(args.output, {
          "status": "sat" if counts["sat"] else "running",
          "pair_count": len(pairs), "chart_count": args.charts,
          "task_count": len(tasks), "processed": len(records),
          "status_counts": dict(sorted(counts.items())),
          "elapsed_seconds": time.monotonic() - started,
          "compact_records": args.compact, "records": records,
        })
      if stop:
        for pending in futures:
          pending.cancel()
        break
  payload = json.loads(args.output.read_text(encoding="utf-8"))
  payload["status"] = "sat" if counts["sat"] else "complete"
  atomic_json(args.output, payload)
  print(json.dumps({
    key: payload[key] for key in (
      "status", "task_count", "processed", "status_counts",
      "elapsed_seconds",
    )
  }, indent=2))


if __name__ == "__main__":
  main()
