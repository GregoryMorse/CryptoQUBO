#!/usr/bin/env python3
"""Probe maximal-leading input radices against ranked square-output radices."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
from pathlib import Path
import subprocess
import sys

from sympy import isprime

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.probe_prime_maxleading_radix_cores import (
  maximal_leading_one_complete_bases,
  save,
)
from scripts.scan_modular_square_bases import (
  ranked_bases,
  ranked_pairs,
  residue_counts,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--input-width", type=int, required=True)
  parser.add_argument("--output-width", type=int, required=True)
  parser.add_argument("--output-rank-limit", type=int, default=32)
  parser.add_argument("--output-enumeration-limit", type=int, default=200000)
  parser.add_argument("--max-pairs", type=int, default=16)
  parser.add_argument("--core-size", type=int, default=12)
  parser.add_argument("--auxiliary-bits", type=int, default=0)
  parser.add_argument("--workers", type=int, default=8)
  parser.add_argument("--threads-per-worker", type=int, default=2)
  parser.add_argument("--iterations", type=int, default=100000)
  parser.add_argument("--timeout", type=float, default=1800)
  parser.add_argument("--seed", type=int, default=30000)
  parser.add_argument("--output-directory", type=Path, required=True)
  args = parser.parse_args()
  if not isprime(args.modulus):
    parser.error("modulus must be prime")
  if not 1 <= args.core_size <= args.modulus:
    parser.error("core size must lie in 1..p")
  if args.auxiliary_bits < 0:
    parser.error("auxiliary bits cannot be negative")

  leading, input_bases = maximal_leading_one_complete_bases(
    args.modulus, args.input_width
  )
  quadratic_residues = {
    value * value % args.modulus for value in range(args.modulus)
  }
  outputs, output_enumerated, output_truncated = ranked_bases(
    args.modulus,
    args.output_width,
    quadratic_residues,
    args.output_rank_limit,
    args.output_enumeration_limit,
  )
  inputs = []
  for basis in input_bases:
    counts = residue_counts(args.modulus, basis)
    inputs.append(((min(counts), sum(counts), -max(counts)), basis, counts))
  pairs = ranked_pairs(args.modulus, inputs, outputs)[:args.max_pairs]
  if not pairs:
    parser.error("the requested square radix family contains no pairs")

  args.output_directory.mkdir(parents=True, exist_ok=True)
  python = ROOT / ".venv" / "bin" / "python"
  if not python.exists():
    python = Path(sys.executable)
  semantic_inputs = ",".join(map(str, range(args.core_size)))
  environment = os.environ.copy()
  environment.update({
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
  })

  def run(index_pair):
    index, (score, input_basis, output_basis) = index_pair
    checkpoint = args.output_directory / f"candidate{index:03d}.json"
    command = [
      str(python), "scripts/search_modular_square_codebook_cegar.py",
      str(args.modulus),
      "--input-basis", ",".join(map(str, input_basis)),
      "--output-basis", ",".join(map(str, output_basis)),
      "--auxiliary-bits", str(args.auxiliary_bits),
      "--semantic-inputs", semantic_inputs,
      "--iterations", str(args.iterations), "--timeout", str(args.timeout),
      "--seed", str(args.seed + index), "--theory-backend", "gurobi",
      "--threads", str(args.threads_per_worker),
      "--soft-memory-limit-gb", "5", "--shrink-farkas-every", "4",
      "--checkpoint", str(checkpoint), "--checkpoint-every", "25",
    ]
    with checkpoint.with_suffix(".log").open("ab") as stream:
      completed = subprocess.run(
        command, cwd=ROOT, env=environment,
        stdout=stream, stderr=subprocess.STDOUT, check=False,
      )
    outcome = (
      json.loads(checkpoint.read_text(encoding="utf-8"))
      if checkpoint.exists() else {"status": "process_failure"}
    )
    coefficients = outcome.get("coefficients", ())
    return {
      "candidate": index,
      "domain_score": list(score),
      "input_basis": list(input_basis),
      "output_basis": list(output_basis),
      "returncode": completed.returncode,
      "status": outcome.get("status"),
      "iterations": outcome.get("iterations"),
      "active_fibers": args.core_size,
      "closure_size": outcome.get("closure_size"),
      "maximum_absolute_coefficient": max(
        map(abs, coefficients), default=None
      ),
      "checkpoint": checkpoint.as_posix(),
    }

  records = []
  manifest = args.output_directory / "manifest.json"
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = {
      pool.submit(run, item): item for item in enumerate(pairs)
    }
    for future in as_completed(futures):
      record = future.result()
      records.append(record)
      save(manifest, {
        "format": "cryptoqubo.maxleading-prime-square-core-probe.v1",
        "modulus": args.modulus,
        "input_width": args.input_width,
        "input_leading_ones": leading,
        "input_family_size": len(input_bases),
        "output_width": args.output_width,
        "output_bases_enumerated": output_enumerated,
        "output_enumeration_truncated": output_truncated,
        "output_rank_limit": args.output_rank_limit,
        "pair_count": len(pairs),
        "auxiliary_bits": args.auxiliary_bits,
        "active_inputs": list(range(args.core_size)),
        "completed": sorted(records, key=lambda item: item["candidate"]),
      })
      print(json.dumps(record), flush=True)


if __name__ == "__main__":
  main()
