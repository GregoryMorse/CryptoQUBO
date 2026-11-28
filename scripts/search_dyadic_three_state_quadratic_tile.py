#!/usr/bin/env python3
"""Search r=9 valuation charts for an ideal five-input/three-state tile."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from functools import reduce
from itertools import permutations, product
import json
import math
from pathlib import Path
import random
import sys
import time

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_power_two_recurrence_charts import RecurrenceChartProfiler


INPUTS = tuple(product((0, 1), repeat=5))
OUTPUTS = tuple(product((0, 1), repeat=3))
FEATURES = np.asarray([
  (
    *bits,
    *(bits[first] * bits[second]
      for first in range(8) for second in range(first + 1, 8)),
    1,
  )
  for inputs in INPUTS for output in OUTPUTS
  for bits in (inputs + output,)
], dtype=float)
LABELINGS = tuple(
  (0, *tail)
  for tail in permutations(range(1, 8))
  if OUTPUTS[tail[0]] in ((0, 0, 1), (0, 1, 1), (1, 1, 1))
)


def canonical_partition(values) -> tuple[int, ...]:
  labels = {}
  return tuple(labels.setdefault(int(value), len(labels)) for value in values)


def exactify(values) -> tuple[int, ...] | None:
  rationals = tuple(Fraction(float(value)).limit_denominator(10000) for value in values)
  denominator = math.lcm(*(value.denominator for value in rationals))
  integers = tuple(value.numerator * (denominator // value.denominator) for value in rationals)
  divisor = reduce(math.gcd, map(abs, integers), 0)
  if divisor:
    integers = tuple(value // divisor for value in integers)
  energies = FEATURES @ np.asarray(integers, dtype=float)
  return integers if np.allclose(energies, np.rint(energies), atol=1e-7) else None


def test_chart(task):
  number, multipliers, partition = task
  for labeling_number, labeling in enumerate(LABELINGS):
    selected = np.asarray([
      8 * row + labeling[partition[row]] for row in range(32)
    ], dtype=np.int64)
    valid = np.zeros(256, dtype=bool)
    valid[selected] = True
    result = linprog(
      np.zeros(FEATURES.shape[1]),
      A_ub=-FEATURES[~valid], b_ub=-np.ones(224),
      A_eq=FEATURES[valid], b_eq=np.zeros(32),
      bounds=[(None, None)] * FEATURES.shape[1], method="highs",
      options={"presolve": True},
    )
    if not result.success:
      continue
    coefficients = exactify(result.x)
    if coefficients is None:
      return {
        "status": "continuous_sat_exactification_failed",
        "number": number, "multipliers": list(multipliers),
        "partition": list(partition), "labeling": list(labeling),
      }
    energies = FEATURES @ np.asarray(coefficients, dtype=float)
    if np.any(energies[valid] != 0) or np.any(energies[~valid] < 1):
      continue
    return {
      "status": "sat", "number": number,
      "multipliers": list(multipliers), "partition": list(partition),
      "labeling_number": labeling_number, "labeling": list(labeling),
      "coefficients": list(coefficients),
      "max_abs_coefficient": max(map(abs, coefficients)),
      "nnz": sum(value != 0 for value in coefficients),
      "l1": sum(map(abs, coefficients)),
    }
  return {"status": "infeasible", "number": number}


def atomic_json(path: Path, payload) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--samples", type=int, default=256)
  parser.add_argument("--workers", type=int, default=32)
  parser.add_argument("--seed", type=int, default=512003)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  profiler = RecurrenceChartProfiler(3)
  rng = random.Random(args.seed)
  candidates = [(1,) * profiler.relevant_width]
  while len(candidates) < max(args.samples * 4, args.samples + 1):
    row = []
    for index in range(profiler.relevant_width):
      period = 1 << (profiler.exponent - index - 1)
      values = range(1, period, 4 if index == 0 else 2)
      row.append(rng.choice(tuple(values)))
    candidates.append(tuple(row))
  unique = {}
  for multipliers in candidates:
    partition = canonical_partition(profiler.state_table(multipliers))
    unique.setdefault(partition, multipliers)
    if len(unique) >= args.samples:
      break
  tasks = [
    (number, multipliers, partition)
    for number, (partition, multipliers) in enumerate(unique.items())
  ]
  started = time.monotonic()
  records = []
  counts = {"sat": 0, "infeasible": 0,
            "continuous_sat_exactification_failed": 0}
  with ProcessPoolExecutor(max_workers=args.workers) as executor:
    futures = [executor.submit(test_chart, task) for task in tasks]
    for future in as_completed(futures):
      record = future.result()
      records.append(record)
      counts[record["status"]] = counts.get(record["status"], 0) + 1
      payload = {
        "format": "cryptoqubo.dyadic-three-state-quadratic-tile.v1",
        "exponent": 9, "samples_requested": args.samples,
        "distinct_partitions": len(tasks), "labelings_per_partition": len(LABELINGS),
        "processed": len(records), "status_counts": counts,
        "elapsed_seconds": time.monotonic() - started,
        "records": records,
      }
      if record["status"] == "sat" or len(records) % 25 == 0:
        atomic_json(args.output, payload)
      if record["status"] == "sat":
        for pending in futures:
          pending.cancel()
        break
  payload["status"] = "sat" if counts["sat"] else "complete"
  atomic_json(args.output, payload)
  print(json.dumps({key: payload[key] for key in (
    "status", "distinct_partitions", "processed", "status_counts",
    "elapsed_seconds",
  )}, indent=2))


if __name__ == "__main__":
  main()
