#!/usr/bin/env python3
"""Cross-test a bank of exact arithmetic boundary rays at new moduli."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
KNOWN_RAYS = {
  "p13-total-l1": (40, -3, 5, -9),
  "p17-boundary-l1": (311, -24, -139, 261),
  "p19-total-l1": (-231, 29, 48, 53),
  "p23-first-c2": (-66, -1, 7, 1),
}


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int, nargs="+")
  parser.add_argument("--channels", type=int, default=2)
  parser.add_argument("--threads-per-solve", type=int, default=2)
  parser.add_argument("--parallel", type=int, default=4)
  parser.add_argument("--time-limit", type=float, default=600.0)
  parser.add_argument(
    "--root", type=Path,
    default=Path("research_results/linear_leaf/ray_bank"),
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  args.root.mkdir(parents=True, exist_ok=True)

  def run(modulus: int, name: str, ratio: tuple[int, ...]) -> dict:
    stem = f"p{modulus}_{name}_channels{int(args.channels)}"
    artifact = args.root / f"{stem}.json"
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
    payload = json.loads(artifact.read_text()) if artifact.exists() else {}
    recovery = payload.get("exact_recovery")
    status = payload.get("status", "error")
    if status == "sat" and recovery == "unrestricted-fixed-witness-fallback":
      status = "fallback-only"
    return {
      "modulus": modulus,
      "ray": name,
      "ratio": ratio,
      "status": status,
      "exact_recovery": recovery,
      "runtime": payload.get("runtime"),
      "node_count": payload.get("node_count"),
      "artifact": artifact.as_posix(),
      "returncode": completed.returncode,
      "stderr_tail": completed.stderr[-1000:],
    }

  jobs = [
    (int(modulus), name, ratio)
    for modulus in args.modulus
    for name, ratio in KNOWN_RAYS.items()
  ]
  records = []
  with ThreadPoolExecutor(max_workers=int(args.parallel)) as pool:
    futures = {pool.submit(run, *job): job for job in jobs}
    for future in as_completed(futures):
      record = future.result()
      records.append(record)
      print(json.dumps(record), flush=True)
  records.sort(key=lambda record: (record["modulus"], record["ray"]))
  payload = {
    "format": "cryptoqubo.modular-boundary-ray-bank.v1",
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
    "tested": len(records),
    "structured_sat": len(payload["structured_sat"]),
  }))


if __name__ == "__main__":
  main()
