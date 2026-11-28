#!/usr/bin/env python3
"""Extract every SAT scan record and launch one fixed-codebook polish per leaf."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import sys


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("input_root", type=Path)
  parser.add_argument("output_root", type=Path)
  parser.add_argument("--timeout", type=float, default=30.0)
  parser.add_argument("--threads", type=int, default=1)
  args = parser.parse_args()

  source_root = args.output_root / "sources"
  fixed_root = args.output_root / "fixed"
  log_root = args.output_root / "logs"
  for directory in (source_root, fixed_root, log_root):
    directory.mkdir(parents=True, exist_ok=True)

  launched = 0
  skipped = 0
  for jsonl in sorted(args.input_root.rglob("*.jsonl")):
    family = jsonl.parent.name
    lane = jsonl.stem
    for line in jsonl.read_text(encoding="utf-8").splitlines():
      if not line.strip():
        continue
      record = json.loads(line)
      if record.get("status") != "sat" or not record.get("coefficients"):
        continue
      pair = int(record.get("pair_index", -1))
      stem = f"{family}_{lane}_pair_{pair}"
      source = source_root / f"{stem}.json"
      output = fixed_root / f"{stem}.json"
      log = log_root / f"{stem}.log"
      if output.exists():
        skipped += 1
        continue
      source.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
      command = [
        sys.executable,
        "scripts/polish_legacy_one_shot_modular_qubo.py",
        str(source),
        "--timeout", str(args.timeout),
        "--threads", str(args.threads),
        "--output", str(output),
      ]
      stream = log.open("w", encoding="utf-8")
      subprocess.Popen(command, stdout=stream, stderr=subprocess.STDOUT)
      launched += 1
  print(json.dumps({"launched": launched, "skipped": skipped}))


if __name__ == "__main__":
  main()
