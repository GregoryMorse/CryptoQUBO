#!/usr/bin/env python3
"""Run one shard of short Farkas-Benders uniform-code probes."""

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
  parser.add_argument("--candidate-timeout", type=float, default=10)
  parser.add_argument("--output-directory", type=Path, required=True)
  args = parser.parse_args()
  args.output_directory.mkdir(parents=True, exist_ok=True)
  stop = args.output_directory / "SAT_FOUND"
  candidates = [weights for weights, decoded in _codebooks()
                if set(Counter(decoded).values()) == {2}]
  counts = {"tested": 0, "sat": 0, "unsat": 0, "unknown": 0,
            "iterations": 0, "conflicts": 0}
  started = time.monotonic()
  for index, weights in enumerate(candidates):
    if index % args.shard_count != args.shard_index or stop.exists():
      continue
    name = "-".join(map(str, weights))
    output = args.output_directory / f"candidate_{index}_{name}.json"
    subprocess.run([
      sys.executable, str(ROOT / "scripts" / "search_dyadic_uniform_code_benders.py"),
      "--weights", ",".join(map(str, weights)),
      "--timeout", str(args.candidate_timeout), "--no-shrink",
      "--output", str(output),
    ], cwd=ROOT, check=True, stdout=subprocess.DEVNULL,
       stderr=subprocess.DEVNULL)
    record = json.loads(output.read_text(encoding="utf-8"))
    counts["tested"] += 1
    counts["iterations"] += int(record["iterations"])
    counts["conflicts"] += int(record["conflict_count"])
    if record["status"] == "sat" and record.get("verified"):
      counts["sat"] += 1
      stop.write_text(str(output) + "\n", encoding="utf-8")
      break
    if record["status"] == "unsat":
      counts["unsat"] += 1
    else:
      counts["unknown"] += 1
  summary = {
    "format": "cryptoqubo.dyadic-uniform-benders-shard.v1",
    "shard_index": args.shard_index, "shard_count": args.shard_count,
    "candidate_count": len(candidates), **counts,
    "elapsed_seconds": time.monotonic() - started,
  }
  path = args.output_directory / f"summary_{args.shard_index}.json"
  temporary = path.with_suffix(".json.tmp")
  temporary.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)
  print(json.dumps(summary))


if __name__ == "__main__":
  main()
