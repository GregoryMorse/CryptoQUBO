#!/usr/bin/env python3
"""Rank and search modular-square radix pairs with the exact aux=0 ILP."""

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
  parser.add_argument("--rank-limit", type=int, default=64)
  parser.add_argument("--enumeration-limit", type=int, default=20000)
  parser.add_argument("--max-pairs", type=int, default=256)
  parser.add_argument("--source-modulus", type=int, default=27)
  parser.add_argument("--coefficient-bound", type=int, default=4096)
  parser.add_argument("--workers", type=int, default=8)
  parser.add_argument("--threads-per-worker", type=int, default=2)
  parser.add_argument("--timeout", type=float, default=45.0)
  parser.add_argument(
    "--selector-formulation",
    choices=("indicator", "big-m", "mobius-energy"),
    default="indicator",
  )
  parser.add_argument("--soft-memory-limit-gb", type=float, default=6.0)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output-directory", type=Path, required=True)
  args = parser.parse_args()
  if args.modulus < 2:
    parser.error("modulus must be at least two")
  if args.input_width < 1 or args.output_width < 1:
    parser.error("radix widths must be positive")
  if args.rank_limit < 1 or args.max_pairs < 1:
    parser.error("rank-limit and max-pairs must be positive")
  if args.workers < 1 or args.threads_per_worker < 1:
    parser.error("worker and thread counts must be positive")

  enumeration_limit = args.enumeration_limit or None
  inputs, input_count, input_truncated = ranked_bases(
    args.modulus,
    args.input_width,
    set(range(args.modulus)),
    args.rank_limit,
    enumeration_limit,
    preferred_total=args.modulus - 1,
  )
  quadratic_residues = {
    value * value % args.modulus for value in range(args.modulus)
  }
  outputs, output_count, output_truncated = ranked_bases(
    args.modulus,
    args.output_width,
    quadratic_residues,
    args.rank_limit,
    enumeration_limit,
  )
  pairs = ranked_pairs(args.modulus, inputs, outputs)[:args.max_pairs]
  output_directory = (
    args.output_directory
    if args.output_directory.is_absolute()
    else ROOT / args.output_directory
  )
  output_directory.mkdir(parents=True, exist_ok=True)
  campaign = {
    "relation": "square",
    "search": "direct-zero-auxiliary-square-frontier",
    "modulus": args.modulus,
    "input_width": args.input_width,
    "output_width": args.output_width,
    "rank_limit": args.rank_limit,
    "enumeration_limit": enumeration_limit,
    "input_bases_enumerated": input_count,
    "output_bases_enumerated": output_count,
    "input_enumeration_truncated": input_truncated,
    "output_enumeration_truncated": output_truncated,
    "ranked_pair_count": len(pairs),
    "source_modulus": args.source_modulus,
    "coefficient_bound": args.coefficient_bound,
    "timeout": args.timeout,
    "selector_formulation": args.selector_formulation,
    "pairs": [
      {
        "number": number,
        "score": list(score),
        "input_basis": list(input_basis),
        "output_basis": list(output_basis),
      }
      for number, (score, input_basis, output_basis) in enumerate(pairs)
    ],
  }
  (output_directory / "campaign.json").write_text(
    json.dumps(campaign, indent=2) + "\n", encoding="utf-8"
  )
  print(
    f"enumerated input={input_count}{'+' if input_truncated else ''}, "
    f"output={output_count}{'+' if output_truncated else ''}; "
    f"searching {len(pairs)} symmetry-distinct pairs",
    flush=True,
  )

  def run(job):
    number, (_score, input_basis, output_basis) = job
    output = output_directory / (
      f"square-n{args.modulus}-p{number:04d}-s{args.seed + number}.json"
    )
    if output.exists():
      try:
        existing = json.loads(output.read_text(encoding="utf-8"))
        if existing.get("status") in {
            "sat", "feasible_timeout", "unsat", "unsat_within_bound",
            "timeout"
        }:
          return output, existing.get("status"), "existing"
      except (OSError, json.JSONDecodeError):
        pass
    command = [
      sys.executable,
      str(ROOT / "scripts" / "search_direct_zero_aux_square_qubo.py"),
      str(args.modulus),
      "--input-basis", ",".join(map(str, input_basis)),
      "--output-basis", ",".join(map(str, output_basis)),
      "--source-modulus", str(args.source_modulus),
      "--coefficient-bound", str(args.coefficient_bound),
      "--timeout", str(args.timeout),
      "--selector-formulation", args.selector_formulation,
      "--threads", str(args.threads_per_worker),
      "--soft-memory-limit-gb", str(args.soft_memory_limit_gb),
      "--seed", str(args.seed + number),
      "--output", str(output),
    ]
    completed = subprocess.run(
      command, cwd=ROOT, text=True, capture_output=True
    )
    status = "process_failure"
    if output.exists():
      try:
        status = json.loads(
          output.read_text(encoding="utf-8")
        ).get("status", status)
      except (OSError, json.JSONDecodeError):
        pass
    return output, status, (
      completed.stdout.strip() or completed.stderr.strip()
    )

  records = []
  with ThreadPoolExecutor(max_workers=args.workers) as executor:
    futures = {
      executor.submit(run, job): job for job in enumerate(pairs)
    }
    for future in as_completed(futures):
      output, status, detail = future.result()
      record = {
        "output": output.relative_to(ROOT).as_posix(),
        "status": status,
        "detail": detail,
      }
      records.append(record)
      (output_directory / "manifest.json").write_text(
        json.dumps({
          **campaign,
          "completed": sorted(
            records, key=lambda item: item["output"]
          ),
        }, indent=2) + "\n",
        encoding="utf-8",
      )
      print(json.dumps(record), flush=True)


if __name__ == "__main__":
  main()
