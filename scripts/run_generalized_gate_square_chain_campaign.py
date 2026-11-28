#!/usr/bin/env python3
"""Parallel exact generalized-gate chain decisions for square radix pairs."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.scan_modular_square_bases import ranked_bases, ranked_pairs


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--input-width", type=int, required=True)
  parser.add_argument("--output-width", type=int, required=True)
  parser.add_argument("--auxiliary-budget", type=int, required=True)
  parser.add_argument("--max-gates", type=int)
  parser.add_argument("--rank-limit", type=int, default=32)
  parser.add_argument("--enumeration-limit", type=int, default=100_000)
  parser.add_argument("--max-pairs", type=int, default=128)
  parser.add_argument("--workers", type=int, default=16)
  parser.add_argument("--timeout", type=float, default=600)
  parser.add_argument("--output-directory", type=Path, required=True)
  args = parser.parse_args()

  quadratic_residues = {
    value * value % args.modulus for value in range(args.modulus)
  }
  inputs, input_count, input_truncated = ranked_bases(
    args.modulus,
    args.input_width,
    set(range(args.modulus)),
    args.rank_limit,
    args.enumeration_limit or None,
    preferred_total=args.modulus - 1,
  )
  outputs, output_count, output_truncated = ranked_bases(
    args.modulus,
    args.output_width,
    quadratic_residues,
    args.rank_limit,
    args.enumeration_limit or None,
  )
  pairs = ranked_pairs(args.modulus, inputs, outputs)[:args.max_pairs]
  maximum_gates = args.max_gates or (
    args.output_width + args.auxiliary_budget
  )
  directory = (
    args.output_directory if args.output_directory.is_absolute()
    else ROOT / args.output_directory
  )
  directory.mkdir(parents=True, exist_ok=True)
  campaign = {
    "format": "cryptoqubo.generalized-gate-square-chain-campaign",
    "modulus": args.modulus,
    "input_width": args.input_width,
    "output_width": args.output_width,
    "auxiliary_budget": args.auxiliary_budget,
    "max_gates": maximum_gates,
    "input_bases_enumerated": input_count,
    "input_enumeration_truncated": input_truncated,
    "output_bases_enumerated": output_count,
    "output_enumeration_truncated": output_truncated,
    "ranked_pairs": len(pairs),
  }
  (directory / "campaign.json").write_text(
    json.dumps(campaign, indent=2) + "\n", encoding="utf-8"
  )

  def run(job):
    number, (_score, input_basis, output_basis) = job
    output = directory / f"pair-{number:05d}.json"
    if output.exists():
      try:
        payload = json.loads(output.read_text(encoding="utf-8"))
        if payload.get("status") in {"sat", "unsat"}:
          return number, output, payload.get("status"), "existing"
      except (OSError, json.JSONDecodeError):
        pass
    command = [
      sys.executable,
      str(ROOT / "scripts" / "search_generalized_gate_radix_chain.py"),
      str(args.modulus),
      "--left-basis", ",".join(map(str, input_basis)),
      "--right-basis", ",".join(map(str, output_basis)),
      "--relation", "square",
      "--max-gates", str(maximum_gates),
      "--auxiliary-budget", str(args.auxiliary_budget),
      "--output", str(output),
    ]
    try:
      completed = subprocess.run(
        command,
        cwd=ROOT,
        text=True,
        capture_output=True,
        timeout=args.timeout,
      )
      detail = completed.stdout.strip() or completed.stderr.strip()
      status = "process_failure"
    except subprocess.TimeoutExpired:
      return number, output, "timeout", "process-level timeout"
    if output.exists():
      try:
        status = json.loads(
          output.read_text(encoding="utf-8")
        ).get("status", status)
      except (OSError, json.JSONDecodeError):
        pass
    return number, output, status, detail

  records = []
  with ThreadPoolExecutor(max_workers=args.workers) as executor:
    futures = {
      executor.submit(run, job): job for job in enumerate(pairs)
    }
    for future in as_completed(futures):
      number, output, status, detail = future.result()
      record = {
        "number": number,
        "output": output.relative_to(ROOT).as_posix(),
        "status": status,
        "detail": detail[-1000:],
      }
      records.append(record)
      print(json.dumps(record), flush=True)
      (directory / "manifest.json").write_text(
        json.dumps({
          **campaign,
          "completed": sorted(records, key=lambda item: item["number"]),
        }, indent=2) + "\n",
        encoding="utf-8",
      )
      if status == "sat":
        for pending in futures:
          pending.cancel()
        break


if __name__ == "__main__":
  main()
