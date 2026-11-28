#!/usr/bin/env python3
"""Extend only unresolved/high-formula cells in a bounded gate catalog."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.bounded_symmetric_gate_qubo import (  # noqa: E402
  synthesize_bounded_symmetric_gate_portfolio,
)


def _append(path: Path, record: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  with path.open("a", encoding="utf-8") as stream:
    stream.write(json.dumps(record, separators=(",", ":")) + "\n")
    stream.flush()


def _completed(path: Path) -> set[tuple[int, int, int]]:
  if not path.exists():
    return set()
  return {
    (row["input_count"], row["accept_mask"], row["cap"])
    for line in path.read_text(encoding="utf-8").splitlines()
    if line.strip() for row in (json.loads(line),)
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("catalog", type=Path)
  parser.add_argument("--input-count", type=int, required=True)
  parser.add_argument("--cap", type=int, required=True)
  parser.add_argument("--maximum-auxiliary", type=int, required=True)
  parser.add_argument("--timeout-per-gauge", type=float, default=2.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--polish", action="store_true")
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if args.shard_count < 1 or not 0 <= args.shard_index < args.shard_count:
    raise ValueError("invalid shard")
  data = json.loads(args.catalog.read_text(encoding="utf-8"))
  jobs = []
  for entry in data["entries"]:
    if entry["input_count"] != args.input_count:
      continue
    frontier = next(
      row for row in entry["coefficient_frontier"]
      if row["cap"] == args.cap
    )
    best = frontier.get("best")
    if best is not None and best.get("source") == "exact symmetric synthesis":
      continue
    jobs.append((entry, frontier))
  done = _completed(args.output)
  for ordinal, (entry, original) in enumerate(jobs):
    if ordinal % args.shard_count != args.shard_index:
      continue
    key = (entry["input_count"], entry["accept_mask"], args.cap)
    if key in done:
      continue
    record = dict(original)
    record["attempts"] = list(original.get("attempts", ()))
    attempted = {
      attempt["auxiliary_count"] for attempt in record["attempts"]
    }
    start = max(attempted, default=-1) + 1
    accepted = tuple(entry["accepted_weights"])
    for auxiliary_count in range(start, args.maximum_auxiliary + 1):
      result = synthesize_bounded_symmetric_gate_portfolio(
        args.input_count, accepted, auxiliary_count, args.cap,
        timeout_per_gauge=args.timeout_per_gauge,
        threads=args.threads, polish=args.polish,
      )
      record["attempts"].append({
        "auxiliary_count": auxiliary_count,
        "status": result.status,
        "seconds": result.seconds,
        "message": result.message,
      })
      if result.status == "sat":
        record["best"] = {
          "source": "exact symmetric synthesis", **result.record()
        }
        break
    record["maximum_auxiliary_searched"] = args.maximum_auxiliary
    _append(args.output, record)
    best = record.get("best")
    print(
      f"n={args.input_count} mask={entry['accept_mask']} cap={args.cap} "
      + (f"aux={best['auxiliary_count']}" if best else "unresolved"),
      flush=True,
    )


if __name__ == "__main__":
  main()
