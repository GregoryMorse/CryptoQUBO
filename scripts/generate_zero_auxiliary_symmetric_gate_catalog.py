#!/usr/bin/env python3
"""Generate every symmetric direct gate through a selected input arity."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.zero_auxiliary_gate_qubo import (
  synthesize_zero_auxiliary_gate_qubo,
)


DEFAULT_OUTPUT = ROOT / "sat_qubo/data/qubo_zero_aux_symmetric_gates.json"


def generate(
    maximum_inputs: int, coefficient_cap: int | None, backend: str,
) -> dict:
  records = []
  for input_count in range(1, maximum_inputs + 1):
    for accepted_mask in range(1 << (input_count + 1)):
      accepted = tuple(
        weight for weight in range(input_count + 1)
        if accepted_mask & (1 << weight)
      )
      truth = tuple(
        int(row.bit_count() in accepted)
        for row in range(1 << input_count)
      )
      result = synthesize_zero_auxiliary_gate_qubo(
        truth, coefficient_cap=coefficient_cap, backend=backend,
      )
      record = result.record()
      record["accepted_popcounts"] = list(accepted)
      records.append(record)
  return {
    "format": "cryptoqubo.zero-aux-symmetric-gates.v1",
    "scope": (
      "complete direct z=f(x) gate census; no witness variables; "
      "lexicographic maxQ,nnz,L1 optimization"
    ),
    "maximum_inputs": maximum_inputs,
    "coefficient_cap": coefficient_cap,
    "backend": backend,
    "records": records,
  }


def summary(payload: dict) -> str:
  lines = [
    "# Complete zero-auxiliary symmetric output-gate catalog",
    "# inputs accepted-popcounts status maxQ nnz L1 coefficients",
  ]
  for record in payload["records"]:
    lines.append(
      f"inputs={record['input_count']} "
      f"K={tuple(record['accepted_popcounts'])} "
      f"status={record['status']} "
      f"maxQ={record['maximum_absolute_coefficient']} "
      f"nnz={record['nonzero_coefficients']} "
      f"L1={record['l1_norm']} "
      f"Q={tuple(record['coefficients']) if record['coefficients'] else None}"
    )
  return "\n".join(lines) + "\n"


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--maximum-inputs", type=int, default=6)
  parser.add_argument("--coefficient-cap", type=int)
  parser.add_argument("--backend", choices=("scipy", "gurobi"), default="scipy")
  parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
  args = parser.parse_args()
  if not 1 <= args.maximum_inputs <= 8:
    raise ValueError("maximum inputs must lie between one and eight")
  payload = generate(args.maximum_inputs, args.coefficient_cap, args.backend)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  text_path = args.output.with_suffix(".txt")
  temporary = text_path.with_suffix(text_path.suffix + ".tmp")
  temporary.write_text(summary(payload), encoding="utf-8")
  temporary.replace(text_path)
  sat = sum(record["status"] == "sat" for record in payload["records"])
  print(f"wrote {sat}/{len(payload['records'])} SAT symmetric gates")


if __name__ == "__main__":
  main()
