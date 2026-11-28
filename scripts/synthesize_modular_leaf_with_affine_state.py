#!/usr/bin/env python3
"""Resynthesize a one-state modular leaf with its minimal affine boundary."""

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
from compiler.modular_quotient_leaf import (
  _encode_bounded,
  verify_modular_quotient_leaf_certificate,
)
from scripts.analyze_modular_state_energy_split import analyze


def _pair_index(variable_count: int, first: int, second: int) -> int:
  if not 0 <= first < second < variable_count:
    raise ValueError("invalid quadratic coefficient coordinates")
  position = 1 + variable_count
  for left in range(variable_count):
    for right in range(left + 1, variable_count):
      if left == first and right == second:
        return position
      position += 1
  raise AssertionError("quadratic coefficient was not found")


def synthesize(payload: dict, *, threads: int, time_limit: float) -> dict:
  boundary = analyze(payload, threads=threads, time_limit=min(60, time_limit))[
    "minimum_integer_boundary"
  ]
  if boundary is None:
    raise ValueError("the selected state labels have no strict affine boundary")
  modulus = int(payload["modulus"])
  target = int(payload["target"]) % modulus
  residue_weights = tuple(map(int, payload["residue_weights"]))
  quotient_weights = tuple(map(int, payload["quotient_weights"]))
  width = len(residue_weights)
  input_count = 2 * width
  auxiliary_count = len(quotient_weights) + 1
  variable_count = input_count + auxiliary_count
  state_variable = variable_count - 1
  state_by_pair = {
    (int(left), int(right)): int(state)
    for left, right, state in payload["color_witnesses"]
  }
  rows = tuple(
    tuple((index >> (input_count - 1 - bit)) & 1
          for bit in range(input_count))
    for index in range(1 << input_count)
  )

  def values(row):
    return (
      sum(bit * weight for bit, weight in zip(row[:width], residue_weights)),
      sum(bit * weight for bit, weight in zip(row[width:], residue_weights)),
    )

  predicate = tuple(
    left < modulus and right < modulus and left * right % modulus == target
    for row in rows for left, right in (values(row),)
  )
  care = tuple(
    left < modulus and right < modulus
    for row in rows for left, right in (values(row),)
  )
  quotient_columns = [[] for _ in quotient_weights]
  state_column = []
  for row in rows:
    left, right = values(row)
    quotient = min(
      max(0, (left * right - target) // modulus), modulus - 2
    )
    for column, bit in zip(
        quotient_columns, _encode_bounded(quotient, quotient_weights)
    ):
      column.append(bit)
    state_column.append(state_by_pair.get((left, right), 0))

  fixed = {1 + state_variable: int(boundary["bias"])}
  for variable, coefficient in enumerate(boundary["weights"]):
    fixed[_pair_index(variable_count, variable, state_variable)] = int(
      coefficient
    )
  result = synthesize_fixed_witness_qubo(
    predicate,
    input_count,
    tuple(quotient_columns) + (tuple(state_column),),
    time_limit=max(1.0, time_limit - min(60, time_limit)),
    cut_batch_size=8192,
    minimize_l1=True,
    eager_constraints=True,
    care_mask=care,
    threads=threads,
    fixed_coefficients=fixed,
  )
  output = dict(payload)
  output["provenance"] = {
    "source": payload.get("provenance"),
    "resynthesis": "minimal strict affine state boundary",
    "boundary": boundary,
  }
  output["result"] = {
    key: value for key, value in asdict(result).items()
    if key != "auxiliary_truth_columns"
  }
  if result.status == "sat":
    valid, message = verify_modular_quotient_leaf_certificate(output)
    if not valid:
      raise AssertionError(message)
    output["resynthesis_verification"] = message
  return output


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("source", type=Path)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--time-limit", type=float, default=600.0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = json.loads(args.source.read_text(encoding="utf-8"))
  result = synthesize(
    payload, threads=int(args.threads), time_limit=float(args.time_limit)
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  coefficients = (result.get("result") or {}).get("coefficients")
  print(json.dumps({
    "status": (result.get("result") or {}).get("status"),
    "maximum_coefficient": (
      max(map(abs, coefficients)) if coefficients is not None else None
    ),
    "nonzero_coefficients": (
      sum(value != 0 for value in coefficients)
      if coefficients is not None else None
    ),
    "message": (result.get("result") or {}).get("message"),
  }))


if __name__ == "__main__":
  main()
