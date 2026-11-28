#!/usr/bin/env python3
"""Benchmark exact factored binary-to-unit-log factoring QUBOs."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import random
import sys
import time
import tracemalloc

import sympy

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.unit_log_factoring import (
  get_power_two_unit_log_factoring_qubo,
)


def _prime(bits: int, rng: random.Random) -> int:
  # Keeping both leading bits set guarantees that two half-width primes have
  # the requested full product width.
  candidate = (
    (3 << (bits-2))
    | rng.getrandbits(max(0, bits-2))
    | 1
  )
  candidate &= (1 << bits)-1
  candidate |= 3 << (bits-2)
  return int(sympy.nextprime(candidate))


def benchmark(target_bits: int, seed: int) -> dict[str, object]:
  if target_bits % 2:
    raise ValueError("benchmark target widths must be even")
  factor_bits = target_bits//2
  rng = random.Random(seed ^ target_bits)
  left = _prime(factor_bits, rng)
  right = _prime(factor_bits, rng)
  target = left*right
  if target.bit_length() != target_bits:
    raise AssertionError("generated semiprime does not have requested width")

  trace_memory = target_bits <= 1024
  if trace_memory:
    tracemalloc.start()
  started = time.perf_counter()
  encoding = get_power_two_unit_log_factoring_qubo(
    target,
    factor_bits,
    factor_bits,
    sign_branch=(left >> 1) & 1,
  )
  built = time.perf_counter()
  witness = encoding.witness(left, right)
  witnessed = time.perf_counter()
  energy = encoding.energy(witness)
  finished = time.perf_counter()
  if trace_memory:
    _current, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
  else:
    peak = None
  if energy != 0:
    raise AssertionError("known factor witness has nonzero energy")
  metrics = encoding.metrics()
  coefficient_bound = metrics.pop("max_abs_coefficient_upper_bound")
  metrics["max_abs_coefficient_upper_bound_bits"] = (
    coefficient_bound.bit_length()
  )
  return {
    "target_bits": target_bits,
    "factor_bits": factor_bits,
    "target": str(target),
    "left_factor": str(left),
    "right_factor": str(right),
    "sign_branch": encoding.sign_branch,
    "build_seconds": built-started,
    "witness_seconds": witnessed-built,
    "verification_seconds": finished-witnessed,
    "peak_traced_bytes": peak,
    "energy": energy,
    "metrics": metrics,
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument(
    "--bits", default="128,256,1024,2048,4096",
    help="comma-separated even target widths",
  )
  parser.add_argument("--seed", type=int, default=0x2AD1C)
  parser.add_argument(
    "--output", type=Path,
    default=Path("research_results/unit_log_factoring_scaling.json"),
  )
  args = parser.parse_args()
  widths = tuple(int(value) for value in args.bits.split(",") if value)
  records = []
  for width in widths:
    record = benchmark(width, args.seed)
    records.append(record)
    print(json.dumps(record), flush=True)
  payload = {
    "backend": "exact shrinking-Hensel factored QUBO",
    "records": records,
    "conclusion": (
      "reference construction is exact but quadratic in variables; "
      "compact interface backend remains the research target"
    ),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )


if __name__ == "__main__":
  main()
