#!/usr/bin/env python3
"""Polish a fixed one-state modular leaf over bounded integer coefficients."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import (
  FixedWitnessQubo,
  _lifted_bits,
  verify_fixed_witness_qubo,
)
from scripts.exactify_power_two_unit_log_qubo import (
  _gurobi_integer_coefficients,
)
from scripts.extract_modular_quotient_farkas import (
  _encode,
  _feature_matrix,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("source", type=Path)
  parser.add_argument("--coefficient-bound", type=int, required=True)
  parser.add_argument("--time-limit", type=float, default=600.0)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--memory-gb", type=float, default=16.0)
  parser.add_argument("--lazy-separation-batch", type=int, default=8192)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  payload = json.loads(args.source.read_text(encoding="utf-8"))
  if payload.get("witness") != "four_color" or int(payload["state_bits"]) != 1:
    raise ValueError("this polisher currently requires a one-state color leaf")
  result = payload.get("result") or {}
  if result.get("status") != "sat" or result.get("coefficients") is None:
    raise ValueError("source does not contain an exact SAT certificate")

  modulus = int(payload["modulus"])
  target = int(payload["target"]) % modulus
  residue_weights = tuple(map(int, payload["residue_weights"]))
  quotient_weights = tuple(map(int, payload["quotient_weights"]))
  width = len(residue_weights)
  input_count = 2 * width
  auxiliary_count = len(quotient_weights) + 1
  variable_count = input_count + auxiliary_count
  semantic_bits = _lifted_bits(input_count)
  left = semantic_bits[:, :width] @ np.asarray(residue_weights)
  right = semantic_bits[:, width:] @ np.asarray(residue_weights)
  care = (left < modulus) & (right < modulus)
  predicate = care & (left * right % modulus == target)
  color = {
    (int(first), int(second)): int(state)
    for first, second, state in payload["color_witnesses"]
  }
  columns = [[] for _ in range(auxiliary_count)]
  zero_rows = []
  for semantic in range(1 << input_count):
    first = int(left[semantic])
    second = int(right[semantic])
    quotient = min(
      max(0, (first * second - target) // modulus), modulus - 2
    )
    bits = _encode(quotient, quotient_weights) + (
      color.get((first, second), 0),
    )
    for column, bit in zip(columns, bits):
      column.append(bit)
    if predicate[semantic]:
      auxiliary = 0
      for bit in bits:
        auxiliary = (auxiliary << 1) | bit
      zero_rows.append((semantic << auxiliary_count) | auxiliary)
  columns = tuple(tuple(map(int, column)) for column in columns)

  lifted = _lifted_bits(variable_count)
  features = _feature_matrix(lifted)
  required = np.repeat(care & ~predicate, 1 << auxiliary_count).astype(np.int8)
  coefficients, message = _gurobi_integer_coefficients(
    features,
    required,
    tuple(zero_rows),
    coefficient_bound=int(args.coefficient_bound),
    timeout=float(args.time_limit),
    threads=int(args.threads),
    soft_memory_limit_gb=float(args.memory_gb),
    lazy_separation_batch=int(args.lazy_separation_batch),
    start=tuple(map(float, result["coefficients"])),
  )
  polished = None
  verification = None
  if coefficients is not None:
    candidate = FixedWitnessQubo(
      "sat", input_count, auxiliary_count, coefficients, columns,
      1, features.shape[0], 0.0, message,
    )
    valid, verification = verify_fixed_witness_qubo(
      tuple(map(bool, predicate)), candidate, care_mask=tuple(map(bool, care))
    )
    if not valid:
      raise AssertionError(verification)
    polished = candidate

  output_payload = {
    "format": "cryptoqubo.modular-quotient-leaf-polish.v1",
    "modulus": modulus,
    "target": target,
    "source": args.source.as_posix(),
    "coefficient_bound": int(args.coefficient_bound),
    "status": "sat" if polished is not None else "unknown",
    "solver_message": message,
    "verification": verification,
    "maximum_coefficient": (
      max(map(abs, coefficients)) if coefficients is not None else None
    ),
    "nonzero_coefficients": (
      sum(value != 0 for value in coefficients)
      if coefficients is not None else None
    ),
    "result": None if polished is None else {
      key: value for key, value in asdict(polished).items()
      if key != "auxiliary_truth_columns"
    },
  }
  rendered = json.dumps(output_payload, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(json.dumps({
    "modulus": modulus,
    "bound": int(args.coefficient_bound),
    "status": output_payload["status"],
    "maximum_coefficient": output_payload["maximum_coefficient"],
    "nonzero_coefficients": output_payload["nonzero_coefficients"],
    "message": message,
  }), flush=True)


if __name__ == "__main__":
  main()
