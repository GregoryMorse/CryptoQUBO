#!/usr/bin/env python3
"""Shard a finite dyadic five-state weight portfolio for the r=10 leaf."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_dyadic_free_state_decoder_benders import search  # noqa: E402


def _write(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--quantum", type=int, default=64)
  parser.add_argument("--shard-index", type=int, required=True)
  parser.add_argument("--shard-count", type=int, required=True)
  parser.add_argument("--per-tuple-timeout", type=float, default=12.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=20265600)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shard_count:
    parser.error("invalid shard index/count")
  values = tuple(range(0, 513, args.quantum))
  tuples = tuple(
    weights for weights in itertools.combinations_with_replacement(values, 5)
    if any(weights)
  )
  selected = tuples[args.shard_index::args.shard_count]
  payload = {
    "format": "cryptoqubo.dyadic1024-state-weight-tuple-scan.v1",
    "quantum": args.quantum,
    "global_tuple_count": len(tuples),
    "shard_index": args.shard_index,
    "shard_count": args.shard_count,
    "selected_tuple_count": len(selected),
    "processed": 0,
    "sat_count": 0,
    "records": [],
  }
  for position, weights in enumerate(selected):
    result = search(
      10, 5, args.per_tuple_timeout, 1, args.threads,
      args.seed + args.shard_index * 100_000 + position,
      0.0, fixed_state_weights=weights,
    )
    record = {
      "state_weights": list(weights),
      "status": result["status"],
      "verified": result["verified"],
      "candidates": result["candidates"],
      "termination": result["termination"],
      "elapsed_seconds": result["elapsed_seconds"],
      "cuts": result["cuts"],
      "last_decoder": result["last_decoder"],
      "result": result["result"],
    }
    payload["records"].append(record)
    payload["processed"] += 1
    payload["sat_count"] += int(result["verified"])
    _write(args.output, payload)
    if result["verified"]:
      break
  print(json.dumps({key: payload[key] for key in (
    "shard_index", "selected_tuple_count", "processed", "sat_count",
  )}))


if __name__ == "__main__":
  main()
