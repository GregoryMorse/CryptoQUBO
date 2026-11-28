#!/usr/bin/env python3
"""Select diverse low-core tuples from a sharded dyadic weight screen."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("input", type=Path)
  parser.add_argument("--count", type=int, default=8)
  parser.add_argument("--exclude-zero", action="store_true")
  parser.add_argument("--output-directory", type=Path, required=True)
  args = parser.parse_args()
  records = []
  for path in sorted(args.input.glob("shard_*.json")):
    payload = json.loads(path.read_text(encoding="utf-8"))
    for record in payload["records"]:
      if not record.get("candidates") or not record.get("cuts"):
        continue
      weights = tuple(map(int, record["state_weights"]))
      if args.exclude_zero and not all(weights):
        continue
      sizes = tuple(len(cut["rows"]) for cut in record["cuts"])
      records.append((min(sizes), float(record["elapsed_seconds"]),
                      weights, record))
  selected = sorted(records)[:args.count]
  args.output_directory.mkdir(parents=True, exist_ok=True)
  manifest = []
  for index, (core_size, elapsed, weights, record) in enumerate(selected):
    artifact = {
      "format": "cryptoqubo.dyadic-free-state-decoder-benders.v1",
      "status": "unknown",
      "verified": False,
      "exponent": 10,
      "state_count": 5,
      "fixed_state_weights": list(weights),
      "cuts": record["cuts"],
      "source": "q64 first-decoder screen",
    }
    path = args.output_directory / f"candidate_{index}.json"
    path.write_text(json.dumps(artifact, indent=2) + "\n", encoding="utf-8")
    manifest.append({
      "index": index, "state_weights": list(weights),
      "minimum_core_size": core_size, "screen_seconds": elapsed,
      "cut_artifact": path.name,
    })
  (args.output_directory / "manifest.json").write_text(
    json.dumps({
      "format": "cryptoqubo.dyadic-state-weight-frontier.v1",
      "selected": manifest,
    }, indent=2) + "\n",
    encoding="utf-8",
  )
  print(json.dumps({"selected": len(manifest), "records": manifest}))


if __name__ == "__main__":
  main()
