#!/usr/bin/env python3
"""Extract and deduplicate affine decoder records from campaign shards."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("inputs", type=Path, nargs="+")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  records = {}
  paths = []
  for source in args.inputs:
    paths.extend(sorted(source.glob("*.json")) if source.is_dir() else [source])
  for path in paths:
    payload = json.loads(path.read_text(encoding="utf-8"))
    candidates = payload.get("records", [payload])
    for record in candidates:
      if not all(key in record for key in (
          "offset", "input_weights", "state_weights")):
        continue
      key = (
        int(record["offset"]),
        tuple(map(int, record["input_weights"])),
        tuple(map(int, record["state_weights"])),
      )
      records.setdefault(key, {
        "offset": key[0], "input_weights": list(key[1]),
        "state_weights": list(key[2]),
      })
  args.output.mkdir(parents=True, exist_ok=True)
  manifest = []
  for index, (key, record) in enumerate(sorted(records.items())):
    name = f"decoder_{index}.json"
    (args.output / name).write_text(
      json.dumps(record, indent=2) + "\n", encoding="utf-8",
    )
    manifest.append({"index": index, "decoder": name,
                     "state_weights": list(key[2])})
  (args.output / "manifest.json").write_text(json.dumps({
    "format": "cryptoqubo.dyadic-decoder-pool.v1",
    "decoder_count": len(manifest), "records": manifest,
  }, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({"decoder_count": len(manifest)}))


if __name__ == "__main__":
  main()
