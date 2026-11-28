#!/usr/bin/env python3
"""Exact zero-local-auxiliary audits of diagonal multiplication transitions."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.diagonal_multiplication_qubo import (
  DiagonalMultiplicationTransition,
)
from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("term_count", type=int)
  parser.add_argument("--time-limit", type=float, default=900)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  relation = DiagonalMultiplicationTransition(args.term_count)
  result = synthesize_fixed_witness_qubo(
    relation,
    relation.n,
    (),
    time_limit=args.time_limit,
    maximum_iterations=3000,
    cut_batch_size=8192,
  )
  payload = {
    "format": "cryptoqubo.diagonal-multiplication-transition-audit.v1",
    "term_count": relation.term_count,
    "carry_bits": relation.carry_bits,
    "semantic_variables": relation.n,
    "local_auxiliaries": 0,
    "result": asdict(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(args.output)


if __name__ == "__main__":
  main()
