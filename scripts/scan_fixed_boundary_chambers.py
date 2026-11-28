#!/usr/bin/env python3
"""Exhaust structured exposure over a finite set of boundary chambers."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("state_source_dir", type=Path)
  parser.add_argument("--channels", type=int, default=2)
  parser.add_argument("--parallel", type=int, default=8)
  parser.add_argument("--threads-per-solve", type=int, default=2)
  parser.add_argument("--time-limit", type=float, default=900.0)
  parser.add_argument("--root", type=Path)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  sources = tuple(sorted(args.state_source_dir.glob("chamber_*.json")))
  if not sources:
    raise ValueError("state source directory contains no chambers")
  result_root = args.root or (
    Path("research_results/linear_leaf/boundary_chambers")
    / f"p{int(args.modulus)}_channels{int(args.channels)}_fixed"
  )
  result_root.mkdir(parents=True, exist_ok=True)

  def run(source: Path) -> dict:
    artifact = result_root / source.name
    completed = subprocess.run(
      [
        sys.executable,
        str(ROOT / "scripts" / "solve_modular_quotient_one_state_mip.py"),
        str(int(args.modulus)),
        "--threads", str(int(args.threads_per_solve)),
        "--time-limit", str(float(args.time_limit)),
        "--state-boundary-template", "arithmetic",
        "--base-chart-template", "column-channels",
        "--chart-channels", str(int(args.channels)),
        "--objective", "feasibility",
        "--fix-state-source", str(source),
        "--output", str(artifact),
      ],
      cwd=ROOT,
      capture_output=True,
      text=True,
      check=False,
    )
    payload = json.loads(artifact.read_text()) if artifact.exists() else {}
    recovery = payload.get("exact_recovery")
    status = payload.get("status", "error")
    if status == "sat" and recovery == "unrestricted-fixed-witness-fallback":
      status = "fallback-only"
    return {
      "source": source.as_posix(),
      "artifact": artifact.as_posix(),
      "status": status,
      "exact_recovery": recovery,
      "runtime": payload.get("runtime"),
      "node_count": payload.get("node_count"),
      "returncode": completed.returncode,
      "stderr_tail": completed.stderr[-1000:],
    }

  records = []
  with ThreadPoolExecutor(max_workers=int(args.parallel)) as pool:
    futures = {pool.submit(run, source): source for source in sources}
    for future in as_completed(futures):
      record = future.result()
      records.append(record)
      print(json.dumps(record), flush=True)
  records.sort(key=lambda record: record["source"])
  payload = {
    "format": "cryptoqubo.fixed-boundary-chamber-scan.v1",
    "modulus": int(args.modulus),
    "channels": int(args.channels),
    "records": records,
    "structured_sat": [
      record for record in records if record["status"] == "sat"
    ],
  }
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2) + "\n")
  print(json.dumps({
    "modulus": int(args.modulus),
    "tested": len(records),
    "structured_sat": len(payload["structured_sat"]),
  }))


if __name__ == "__main__":
  main()
