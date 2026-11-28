#!/usr/bin/env python3
"""Iterate collective dual-obstruction repair for a checksum codebook.

Each round selects one checksum-compatible representative per semantic fiber
while separating every invalid row accumulated from earlier Farkas supports.
The resulting codebook is then exhaustively tested on the checksum slice.
This driver is intended for small bottom-up primes, where exact slice
enumeration is cheap and exposes whether coordinated repair converges.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import sys
import time


def witness_signature(payload: dict) -> tuple[tuple[int, ...], ...]:
  return tuple(
    tuple(map(int, witness["original"]))
    for witness in payload.get("zero_witnesses", ())
  )


def obstruction_support(
    payload: dict,
) -> set[tuple[str, tuple[int, ...]]]:
  return {
    (item["kind"], tuple(map(int, item["row"])))
    for item in payload.get("dual_obstruction_support", ())
    if item.get("kind") in ("invalid_margin", "valid_nonnegative")
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificate", type=Path)
  parser.add_argument("initial_probe", type=Path)
  parser.add_argument("--output-dir", type=Path, required=True)
  parser.add_argument("--prefix", default="checksum_collective")
  parser.add_argument("--iterations", type=int, default=20)
  parser.add_argument("--coefficient-bound", type=float, default=30.0)
  parser.add_argument("--master-time-limit", type=float, default=300.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=3700)
  args = parser.parse_args()

  args.output_dir.mkdir(parents=True, exist_ok=True)
  probes = [args.initial_probe]
  seen_signatures = set()
  cut_bank: set[tuple[str, tuple[int, ...]]] = set()
  history = []
  started = time.time()
  status = "iteration_limit"
  for iteration in range(1, args.iterations + 1):
    for probe in probes[-1:]:
      cut_bank.update(obstruction_support(json.loads(
        probe.read_text(encoding="utf-8")
      )))
    master = args.output_dir / f"{args.prefix}_master_i{iteration}.json"
    command = [
      sys.executable,
      str(Path(__file__).with_name("solve_checksum_margin_master.py")),
      str(args.certificate),
    ]
    for probe in probes:
      command.extend(("--probe", str(probe)))
    command.extend((
      "--include-dual-support",
      "--coefficient-bound", str(args.coefficient_bound),
      "--time-limit", str(args.master_time_limit),
      "--threads", str(args.threads),
      "--seed", str(args.seed + iteration),
      "--output", str(master),
    ))
    subprocess.run(command, check=True)
    master_payload = json.loads(master.read_text(encoding="utf-8"))
    master_status = master_payload["status"]
    record = {
      "iteration": iteration,
      "cut_bank_rows": len(cut_bank),
      "master_status": master_status,
      "master_runtime_seconds": master_payload["runtime_seconds"],
      "master": str(master),
    }
    history.append(record)
    if master_status != "sat":
      status = f"master_{master_status}"
      break
    signature = witness_signature(master_payload)
    if signature in seen_signatures:
      status = "repeated_codebook"
      break
    seen_signatures.add(signature)

    residual = args.output_dir / f"{args.prefix}_residual_i{iteration}.json"
    subprocess.run([
      sys.executable,
      str(Path(__file__).with_name("probe_checksum_residual_quadratics.py")),
      str(master),
      "--exact-slice",
      "--output", str(residual),
    ], check=True)
    residual_payload = json.loads(residual.read_text(encoding="utf-8"))
    new_rows = obstruction_support(residual_payload) - cut_bank
    record.update({
      "residual": str(residual),
      "sample_margin": residual_payload["sample_margin"],
      "dual_support_rows": residual_payload[
        "dual_obstruction_support_size"
      ],
      "new_dual_support_rows": len(new_rows),
      "new_invalid_margin_rows": sum(
        kind == "invalid_margin" for kind, _row in new_rows
      ),
      "new_valid_nonnegative_rows": sum(
        kind == "valid_nonnegative" for kind, _row in new_rows
      ),
      "single_row_span_collisions": residual_payload[
        "sampled_quadratic_span_collisions"
      ],
    })
    margin = residual_payload["sample_margin"]
    if margin is not None and margin > 1e-8:
      status = "positive_exact_slice_margin"
      break
    if not new_rows:
      status = "stalled_no_new_cuts"
      break
    probes.append(residual)

  result = {
    "format": "cryptoqubo.checksum-collective-cegar.v1",
    "status": status,
    "certificate": str(args.certificate),
    "initial_probe": str(args.initial_probe),
    "runtime_seconds": time.time() - started,
    "iterations_completed": len(history),
    "distinct_codebooks": len(seen_signatures),
    "final_cut_bank_rows": len(cut_bank),
    "history": history,
  }
  summary = args.output_dir / f"{args.prefix}_summary.json"
  summary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(result, indent=2))


if __name__ == "__main__":
  main()
