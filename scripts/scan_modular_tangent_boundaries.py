#!/usr/bin/env python3
"""Scan determinant-surface tangent rays for a structured modular leaf."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]


def tangent_ratio(modulus: int, left: int) -> tuple[int, int, int, int]:
  """Return the tangent plane to ``x*y-p*q=1`` at one valid point."""

  right = pow(left, -1, modulus)
  return -(left * right + 1), right, left, -modulus


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--channels", type=int, default=2)
  parser.add_argument("--threads-per-solve", type=int, default=2)
  parser.add_argument("--parallel", type=int, default=2)
  parser.add_argument("--time-limit", type=float, default=300.0)
  parser.add_argument(
    "--root", type=Path,
    default=Path("research_results/linear_leaf/tangent_boundaries"),
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  modulus = int(args.modulus)
  if modulus < 3:
    raise ValueError("modulus must be at least three")
  root = args.root
  root.mkdir(parents=True, exist_ok=True)

  def run(left: int) -> dict:
    ratio = tangent_ratio(modulus, left)
    stem = f"p{modulus}_a{left}_channels{int(args.channels)}"
    artifact = root / f"{stem}.json"
    completed = subprocess.run(
      [
        sys.executable,
        str(ROOT / "scripts" / "solve_modular_quotient_one_state_mip.py"),
        str(modulus),
        "--threads", str(int(args.threads_per_solve)),
        "--time-limit", str(float(args.time_limit)),
        "--state-boundary-template", "ray",
        "--boundary-ratio", *(str(value) for value in ratio),
        "--base-chart-template", "column-channels",
        "--chart-channels", str(int(args.channels)),
        "--objective", "feasibility",
        "--output", str(artifact),
      ],
      cwd=ROOT,
      capture_output=True,
      text=True,
      check=False,
    )
    payload = (
      json.loads(artifact.read_text(encoding="utf-8"))
      if artifact.exists() else {}
    )
    recovery = payload.get("exact_recovery")
    structured_sat = (
      payload.get("status") == "sat"
      and recovery != "unrestricted-fixed-witness-fallback"
    )
    return {
      "left": left,
      "right": pow(left, -1, modulus),
      "ratio": ratio,
      "status": "sat" if structured_sat else payload.get("status", "error"),
      "exact_recovery": recovery,
      "runtime": payload.get("runtime"),
      "node_count": payload.get("node_count"),
      "artifact": artifact.as_posix(),
      "returncode": completed.returncode,
      "stderr_tail": completed.stderr[-1000:],
    }

  records = []
  with ThreadPoolExecutor(max_workers=int(args.parallel)) as pool:
    futures = {pool.submit(run, left): left for left in range(1, modulus)}
    for future in as_completed(futures):
      record = future.result()
      records.append(record)
      print(json.dumps(record), flush=True)
  records.sort(key=lambda record: int(record["left"]))
  payload = {
    "format": "cryptoqubo.modular-tangent-boundary-scan.v1",
    "modulus": modulus,
    "channels": int(args.channels),
    "boundary_family": "b*x+a*y-p*q-(a*b+1)",
    "records": records,
    "structured_sat": [
      record for record in records if record["status"] == "sat"
    ],
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(json.dumps({
    "modulus": modulus,
    "tested": len(records),
    "structured_sat": len(payload["structured_sat"]),
  }))


if __name__ == "__main__":
  main()
