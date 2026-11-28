#!/usr/bin/env python3
"""Run one shard of the uniform-two-representation five-code portfolio."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.scan_dyadic_contribution_grouped_codes import _codebooks  # noqa: E402


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--shard-index", type=int, required=True)
  parser.add_argument("--shard-count", type=int, required=True)
  parser.add_argument("--candidate-timeout", type=float, default=15)
  parser.add_argument("--output-directory", type=Path, required=True)
  args = parser.parse_args()
  args.output_directory.mkdir(parents=True, exist_ok=True)
  stop = args.output_directory / "SAT_FOUND"
  candidates = [
    weights for weights, decoded in _codebooks()
    if set(Counter(decoded).values()) == {2}
  ]
  tested = sat = infeasible = unknown = 0
  started = time.monotonic()
  for index, weights in enumerate(candidates):
    if index % args.shard_count != args.shard_index or stop.exists():
      continue
    name = "-".join(map(str, weights))
    output = args.output_directory / f"candidate_{index}_{name}.json"
    command = [
      sys.executable,
      str(ROOT / "scripts" / "search_dyadic_contribution_redundant_code.py"),
      "--weights", ",".join(map(str, weights)),
      "--bound", "4096",
      "--timeout", str(args.candidate_timeout),
      "--threads", "1",
      "--seed", str(index),
      "--output", str(output),
    ]
    subprocess.run(command, cwd=ROOT, check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    record = json.loads(output.read_text(encoding="utf-8"))
    tested += 1
    if record["status"] == "sat" and record.get("verified"):
      sat += 1
      stop.write_text(str(output) + "\n", encoding="utf-8")
      break
    if record["status"] == "unsat_within_bound":
      infeasible += 1
    else:
      unknown += 1
  summary = {
    "format": "cryptoqubo.dyadic-uniform-redundant-shard.v1",
    "shard_index": args.shard_index,
    "shard_count": args.shard_count,
    "candidate_count": len(candidates),
    "tested": tested,
    "sat": sat,
    "infeasible": infeasible,
    "unknown": unknown,
    "elapsed_seconds": time.monotonic() - started,
  }
  path = args.output_directory / f"summary_{args.shard_index}.json"
  temporary = path.with_suffix(".json.tmp")
  temporary.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)
  print(json.dumps(summary))


if __name__ == "__main__":
  main()
