#!/usr/bin/env python3
"""Launch global free-fiber coefficient polishing for a directory of leaves."""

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
  parser.add_argument("--timeout", type=float, default=180.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--target-max", type=int, default=2)
  args = parser.parse_args()

  output_root = args.output_root / "global"
  log_root = args.output_root / "logs"
  output_root.mkdir(parents=True, exist_ok=True)
  log_root.mkdir(parents=True, exist_ok=True)
  launched = 0
  skipped = 0
  for source in sorted(args.input_root.rglob("*.json")):
    try:
      record = json.loads(source.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, OSError):
      continue
    if not record.get("coefficients"):
      continue
    output = output_root / source.name
    log = log_root / f"{source.stem}.log"
    if output.exists():
      skipped += 1
      continue
    command = [
      sys.executable,
      "scripts/polish_legacy_one_shot_global.py",
      str(source),
      "--timeout", str(args.timeout),
      "--threads", str(args.threads),
      "--max-only", "--target-max", str(args.target_max),
      "--output", str(output),
    ]
    stream = log.open("w", encoding="utf-8")
    subprocess.Popen(command, stdout=stream, stderr=subprocess.STDOUT)
    launched += 1
  print(json.dumps({"launched": launched, "skipped": skipped}))


if __name__ == "__main__":
  main()
