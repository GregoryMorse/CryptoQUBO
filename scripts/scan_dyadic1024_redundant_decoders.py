#!/usr/bin/env python3
"""Shard redundant-representative transversal probes over decoder records."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_dyadic_fixed_decoder_transversal import search  # noqa: E402


def _write(path, payload):
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("input", type=Path)
  parser.add_argument("--shard-index", type=int, required=True)
  parser.add_argument("--shard-count", type=int, required=True)
  parser.add_argument("--per-decoder-timeout", type=float, default=12.0)
  parser.add_argument("--seed", type=int, default=20265800)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  decoders = {}
  for path in sorted(args.input.glob("shard_*.json")):
    payload = json.loads(path.read_text(encoding="utf-8"))
    for record in payload["records"]:
      decoder = record.get("last_decoder")
      if not decoder:
        continue
      key = (decoder["offset"], tuple(decoder["input_weights"]),
             tuple(decoder["state_weights"]))
      decoders[key] = decoder
  ordered = tuple(decoders[key] for key in sorted(decoders))
  selected = ordered[args.shard_index::args.shard_count]
  payload = {
    "format": "cryptoqubo.dyadic1024-redundant-decoder-scan.v1",
    "global_decoder_count": len(ordered),
    "shard_index": args.shard_index,
    "shard_count": args.shard_count,
    "selected_decoder_count": len(selected),
    "processed": 0,
    "sat_count": 0,
    "records": [],
  }
  for position, decoder in enumerate(selected):
    result = search(
      decoder["offset"], tuple(decoder["input_weights"]),
      tuple(decoder["state_weights"]), args.per_decoder_timeout, 1000, 1,
      args.seed + args.shard_index * 100_000 + position, 1.0,
    )
    payload["records"].append(result)
    payload["processed"] += 1
    payload["sat_count"] += int(result["verified"])
    _write(args.output, payload)
    if result["verified"]:
      break
  print(json.dumps({"processed": payload["processed"],
                    "sat_count": payload["sat_count"]}))


if __name__ == "__main__":
  main()
