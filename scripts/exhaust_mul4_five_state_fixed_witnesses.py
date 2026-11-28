#!/usr/bin/env python3
"""Check every structural one-bit continuation of the five-state low core."""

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
from scripts.search_mul4_streaming_continuation import (
  mul4_five_state_continuation_problem,
)


def _write(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  table, care, candidates = mul4_five_state_continuation_problem(
    (0, 1, 2, 3, 4)
  )
  attempts = []
  winner = None
  for index, (name, column) in enumerate(candidates):
    result = synthesize_fixed_witness_qubo(
      table,
      18,
      (column,),
      care_mask=care,
      time_limit=180,
      maximum_iterations=1000,
      cut_batch_size=8192,
    )
    record = {
      "index": index,
      "name": name,
      "status": result.status,
      "iterations": result.iterations,
      "cuts": result.cuts,
      "elapsed": result.elapsed,
      "encoding": asdict(result) if result.status == "sat" else None,
    }
    attempts.append(record)
    if result.status == "sat":
      winner = record
    _write(args.output, {
      "format": "cryptoqubo.mul4-five-state-fixed-witnesses.v1",
      "status": "sat" if winner else "in-progress",
      "winner": winner,
      "attempts": attempts,
    })
    print(json.dumps(record), flush=True)
    if winner:
      break
  _write(args.output, {
    "format": "cryptoqubo.mul4-five-state-fixed-witnesses.v1",
    "relation": "complete 4x4 high continuation over the five-state low3 core",
    "complete_internal_variables": 6,
    "status": "sat" if winner else "not-found",
    "winner": winner,
    "attempts": attempts,
    "scope_note": "fixed structural carry and partial-product witnesses only",
  })


if __name__ == "__main__":
  main()
