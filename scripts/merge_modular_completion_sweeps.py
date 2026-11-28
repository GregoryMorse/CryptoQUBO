#!/usr/bin/env python3
"""Validate and merge disjoint modular catalog-completion sweep artifacts."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("sources", type=Path, nargs="+")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  shards = [json.loads(path.read_text(encoding="utf-8")) for path in args.sources]
  moduli = {int(shard["modulus"]) for shard in shards}
  spaces = {int(shard["completion_space"]) for shard in shards}
  if len(moduli) != 1 or len(spaces) != 1:
    raise ValueError("shards disagree on modulus or completion space")
  completion_space = spaces.pop()
  ranges = sorted(
    (int(shard["completion_start"]), int(shard["completion_stop"]), shard)
    for shard in shards
  )
  cursor = 0
  for start, stop, shard in ranges:
    if start != cursor or not start < stop:
      raise ValueError(f"completion range gap or overlap at {cursor}: {start}:{stop}")
    if int(shard["completions_tested"]) != stop - start:
      raise ValueError(f"shard {start}:{stop} did not complete")
    cursor = stop
  if cursor != completion_space:
    raise ValueError(f"shards stop at {cursor}, expected {completion_space}")
  exactified = all(bool(shard["conflicts_exactified"]) for _, _, shard in ranges)
  infeasible = sum(int(shard["lp_infeasible"]) for _, _, shard in ranges)
  feasible = sum(int(shard["lp_feasible"]) for _, _, shard in ranges)
  exact_failures = sum(
    int(shard["exact_conflict_failures"]) for _, _, shard in ranges
  )
  exact_conflicts = []
  seen = set()
  for _start, _stop, shard in ranges:
    for conflict in shard["exact_conflicts"]:
      key = tuple(tuple(map(int, choice)) for choice in conflict["choices"])
      if key not in seen:
        exact_conflicts.append(conflict)
        seen.add(key)
  sat_shard = next(
    (shard for _, _, shard in ranges if shard["status"] == "sat"), None
  )
  status = (
    "sat" if sat_shard is not None else
    "fiber-exhausted-exact" if exactified and infeasible == completion_space
    and not exact_failures else
    "fiber-exhausted-numerical" if not exactified
    and infeasible == completion_space else
    "unknown"
  )
  result = {
    "format": "cryptoqubo.modular-catalog-completion-sweep.v1",
    "modulus": moduli.pop(),
    "completion_space": completion_space,
    "completion_start": 0,
    "completion_stop": completion_space,
    "completions_tested": completion_space,
    "lp_infeasible": infeasible,
    "lp_feasible": feasible,
    "conflicts_exactified": exactified,
    "exact_conflict_failures": exact_failures,
    "exact_conflicts": exact_conflicts,
    "exact_conflict_count": len(exact_conflicts),
    "status": status,
    "winning_completion": (
      None if sat_shard is None else sat_shard["winning_completion"]
    ),
    "result": None if sat_shard is None else sat_shard["result"],
    "shards": tuple({
      "completion_start": start,
      "completion_stop": stop,
      "status": shard["status"],
      "elapsed": shard["elapsed"],
    } for start, stop, shard in ranges),
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(json.dumps({
    "modulus": result["modulus"],
    "status": status,
    "tested": completion_space,
    "infeasible": infeasible,
    "feasible": feasible,
    "exact_conflicts": len(exact_conflicts),
  }))


if __name__ == "__main__":
  main()
