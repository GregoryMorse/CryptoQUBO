#!/usr/bin/env python3
"""Select high-ambiguity affine decoders for deep transversal searches."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("input", type=Path)
  parser.add_argument("--count", type=int, default=8)
  parser.add_argument("--output-directory", type=Path, required=True)
  args = parser.parse_args()
  candidates = []
  for path in sorted(args.input.glob("shard_*.json")):
    payload = json.loads(path.read_text(encoding="utf-8"))
    for record in payload["records"]:
      if record["status"] != "unknown":
        continue
      if record["termination"] == "oracle unknown":
        continue
      score = (
        -float(record["valid_label_cardinality_mean"]),
        -int(record["ambiguous_semantics"]),
        -int(record["candidates"]),
        tuple(record["state_weights"]),
        tuple(record["input_weights"]),
      )
      candidates.append((score, record))
  selected = sorted(candidates, key=lambda item: item[0])[:args.count]
  args.output_directory.mkdir(parents=True, exist_ok=True)
  manifest = []
  for index, (_score, record) in enumerate(selected):
    decoder = {
      "offset": record["offset"],
      "input_weights": record["input_weights"],
      "state_weights": record["state_weights"],
    }
    name = f"decoder_{index}.json"
    (args.output_directory / name).write_text(
      json.dumps(decoder, indent=2) + "\n", encoding="utf-8",
    )
    manifest.append({
      "index": index, "decoder": name,
      "state_weights": record["state_weights"],
      "ambiguous_semantics": record["ambiguous_semantics"],
      "valid_label_cardinality_mean": record["valid_label_cardinality_mean"],
      "short_candidates": record["candidates"],
    })
  (args.output_directory / "manifest.json").write_text(
    json.dumps({
      "format": "cryptoqubo.redundant-decoder-frontier.v1",
      "selected": manifest,
    }, indent=2) + "\n", encoding="utf-8",
  )
  print(json.dumps({"selected": manifest}))


if __name__ == "__main__":
  main()
