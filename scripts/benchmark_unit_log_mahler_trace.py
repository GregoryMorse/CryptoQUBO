#!/usr/bin/env python3
"""Benchmark the exact linear-work Mahler lift-state generator."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import random
import sys
import time
import tracemalloc

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.unit_log_factoring import (
  mahler_lift_components,
  mahler_lift_trace,
)


def benchmark(width: int, seed: int) -> dict[str, object]:
  rng = random.Random(seed ^ width)
  exponent = rng.getrandbits(width)
  tracemalloc.start()
  started = time.perf_counter()
  trace = mahler_lift_trace(exponent, width)
  seconds = time.perf_counter() - started
  _current, peak = tracemalloc.get_traced_memory()
  tracemalloc.stop()
  if len(trace) != width - 1:
    raise AssertionError("Mahler trace has the wrong length")
  checks = {
    1,
    2,
    3,
    width // 4,
    width // 2,
    3 * width // 4,
    width - 1,
  }
  for old_width in sorted(
      value for value in checks if 1 <= value < width
  ):
    expected = mahler_lift_components(
      exponent % (1 << old_width), old_width
    )
    if trace[old_width - 1] != expected:
      raise AssertionError(f"lift mismatch at width {old_width}")
  return {
    "width": width,
    "lift_steps": len(trace),
    "seconds": seconds,
    "peak_traced_bytes": peak,
    "lucas_one_steps": sum(step[1] for step in trace),
    "verified_sample_steps": len(checks),
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--widths", default="128,256,1024,2048,4096")
  parser.add_argument("--seed", type=int, default=0x5A17)
  parser.add_argument(
    "--output",
    type=Path,
    default=Path("research_results/unit_log_mahler_trace_scaling.json"),
  )
  args = parser.parse_args()
  records = [
    benchmark(int(value), args.seed)
    for value in args.widths.split(",") if value
  ]
  payload = {
    "backend": "one modular power plus linear Mahler lift-state scan",
    "records": records,
    "scope": (
      "semantic recurrence generation only; compact ideal-QUBO state "
      "recurrence remains to be certified"
    ),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )
  print(json.dumps(payload))


if __name__ == "__main__":
  main()
