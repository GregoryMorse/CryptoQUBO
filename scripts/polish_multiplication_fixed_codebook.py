#!/usr/bin/env python3
"""Re-synthesize smaller exact coefficients for a fixed multiplication codebook."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo
from compiler.multiplication_qubo import make_rectangular_multiplication_relation


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificate", type=Path)
  parser.add_argument("--maximum-denominator", type=int, required=True)
  parser.add_argument("--time-limit", type=float, default=900)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  source = json.loads(args.certificate.read_text(encoding="utf-8"))
  first_bits = int(source["first_bits"])
  second_bits = int(source["second_bits"])
  input_count = 2 * (first_bits + second_bits)
  columns = tuple(map(tuple, source["refinement_columns"]))
  result = synthesize_fixed_witness_qubo(
    make_rectangular_multiplication_relation(first_bits, second_bits),
    input_count,
    columns,
    time_limit=args.time_limit,
    maximum_iterations=10000,
    cut_batch_size=8192,
    max_denominator=args.maximum_denominator,
    minimize_l1=True,
  )
  payload = {
    "format": "cryptoqubo.multiplication-coefficient-polish.v1",
    "source": str(args.certificate),
    "first_bits": first_bits,
    "second_bits": second_bits,
    "maximum_denominator": args.maximum_denominator,
    "result": asdict(result),
  }
  if result.coefficients:
    payload["metrics"] = {
      "maximum_absolute_coefficient": max(map(abs, result.coefficients)),
      "l1": sum(map(abs, result.coefficients)),
      "nonzero_coefficients": sum(
        coefficient != 0 for coefficient in result.coefficients
      ),
    }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "status": result.status,
    "message": result.message,
    "metrics": payload.get("metrics"),
  }), flush=True)


if __name__ == "__main__":
  main()
