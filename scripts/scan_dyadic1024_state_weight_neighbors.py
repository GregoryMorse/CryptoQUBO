#!/usr/bin/env python3
"""Screen radius-one q32 neighbors of evidence-ranked q64 weight tuples."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_dyadic_free_state_decoder_benders import search  # noqa: E402


def _weights(path: Path):
  payload = json.loads(path.read_text(encoding="utf-8"))
  return tuple(tuple(map(int, row["state_weights"]))
               for row in payload["selected"])


def _write(path, payload):
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--manifest", type=Path, action="append", required=True)
  parser.add_argument("--step", type=int, default=32)
  parser.add_argument("--shard-index", type=int, required=True)
  parser.add_argument("--shard-count", type=int, required=True)
  parser.add_argument("--per-tuple-timeout", type=float, default=12.0)
  parser.add_argument("--seed", type=int, default=20266400)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  seeds = {weights for path in args.manifest for weights in _weights(path)}
  neighbors = set()
  for weights in seeds:
    for position in range(5):
      for delta in (-args.step, args.step):
        changed = list(weights)
        changed[position] += delta
        if not 0 <= changed[position] <= 512:
          continue
        candidate = tuple(sorted(changed))
        if candidate not in seeds and any(value % 64 for value in candidate):
          neighbors.add(candidate)
  ordered = tuple(sorted(neighbors))
  selected = ordered[args.shard_index::args.shard_count]
  payload = {
    "format": "cryptoqubo.dyadic1024-state-weight-neighbor-scan.v1",
    "step": args.step,
    "seed_tuple_count": len(seeds),
    "global_tuple_count": len(ordered),
    "shard_index": args.shard_index,
    "shard_count": args.shard_count,
    "selected_tuple_count": len(selected),
    "processed": 0,
    "sat_count": 0,
    "records": [],
  }
  for position, weights in enumerate(selected):
    result = search(
      10, 5, args.per_tuple_timeout, 1, 1,
      args.seed + args.shard_index * 100_000 + position,
      0.0, fixed_state_weights=weights,
    )
    payload["records"].append({
      "state_weights": list(weights),
      "status": result["status"],
      "verified": result["verified"],
      "candidates": result["candidates"],
      "termination": result["termination"],
      "elapsed_seconds": result["elapsed_seconds"],
      "cuts": result["cuts"],
      "last_decoder": result["last_decoder"],
      "result": result["result"],
    })
    payload["processed"] += 1
    payload["sat_count"] += int(result["verified"])
    _write(args.output, payload)
    if result["verified"]:
      break
  print(json.dumps({"processed": payload["processed"],
                    "sat_count": payload["sat_count"]}))


if __name__ == "__main__":
  main()
