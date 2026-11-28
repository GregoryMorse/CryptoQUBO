#!/usr/bin/env python3
"""Exactify one fixed six-coordinate deletion of a seven-bit 3x4 codebook."""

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
from scripts.search_mul3x4_six_aux_alternating import six_column_seed


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--certificate", type=Path, required=True)
  parser.add_argument("--omit", type=int, required=True)
  parser.add_argument("--time-limit", type=float, default=1800)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  result = synthesize_fixed_witness_qubo(
    make_rectangular_multiplication_relation(3, 4),
    14,
    six_column_seed(args.omit, args.certificate),
    time_limit=args.time_limit,
    maximum_iterations=3000,
    cut_batch_size=8192,
  )
  payload = {
    "format": "cryptoqubo.mul3x4-six-aux-fixed-deletion.v1",
    "relation": "unsigned-3-by-4-multiplication",
    "auxiliaries": 6,
    "seed_certificate": str(args.certificate),
    "omitted_coordinate": args.omit,
    **asdict(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(args.output)


if __name__ == "__main__":
  main()
