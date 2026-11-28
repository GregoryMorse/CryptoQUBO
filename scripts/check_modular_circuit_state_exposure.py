#!/usr/bin/env python3
"""Check a circuit-CSP state labeling against the complete exposure LP."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import itertools
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo


def _encode(value: int, weights: tuple[int, ...]) -> tuple[int, ...]:
  prefix = sum(weights[:-1])
  final = int(value > prefix)
  remainder = value - final * weights[-1]
  bits = tuple((remainder >> bit) & 1
               for bit in range(len(weights) - 1)) + (final,)
  if sum(bit * weight for bit, weight in zip(bits, weights)) != value:
    raise AssertionError("bounded quotient encoding failed")
  return bits


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("source", type=Path)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--time-limit", type=float, default=120.0)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  source = json.loads(args.source.read_text(encoding="utf-8"))
  if source.get("intersection_status") != "sat":
    raise ValueError("source does not contain a circuit-CSP SAT witness")
  modulus = int(source["modulus"])
  target = 1
  quotient_weights = tuple(map(int, source.get(
    "quotient_weights", (1, 2, 4, 8, 14) if modulus == 31 else ()
  )))
  if not quotient_weights:
    width_q = (modulus - 2).bit_length()
    prefix = tuple(1 << bit for bit in range(width_q - 1))
    quotient_weights = prefix + (modulus - 2 - sum(prefix),)
  width = (modulus - 1).bit_length()
  input_count = 2 * width
  rows = tuple(itertools.product((0, 1), repeat=input_count))

  def values(row):
    return (
      sum(bit << index for index, bit in enumerate(row[:width])),
      sum(bit << index for index, bit in enumerate(row[width:])),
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
  for row in rows:
    left, right = values(row)
    quotient = min(max(0, (left * right - target) // modulus), modulus - 2)
    for column, bit in zip(quotient_columns, _encode(quotient, quotient_weights)):
      column.append(bit)
  state_by_pair = {
    (int(item["x"]), int(item["y"])): int(item["state"])
    for item in source["satisfying_state"]
  }
  state_column = tuple(
    state_by_pair.get(values(row), 0) for row in rows
  )
  result = synthesize_fixed_witness_qubo(
    predicate,
    input_count,
    tuple(quotient_columns) + (state_column,),
    time_limit=float(args.time_limit),
    minimize_l1=False,
    eager_constraints=True,
    care_mask=care,
    threads=int(args.threads),
  )
  payload = {
    "format": "cryptoqubo.modular-circuit-state-exposure-check.v1",
    "source": args.source.as_posix(),
    "modulus": modulus,
    "target": target,
    "minimum_anf_degree_on_valid_rows": source.get(
      "minimum_anf_degree_on_valid_rows"
    ),
    "minimum_anf_terms": source.get("minimum_anf_terms", ()),
    "result": {
      key: value for key, value in asdict(result).items()
      if key != "auxiliary_truth_columns"
    },
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(json.dumps({
    "modulus": modulus,
    "status": result.status,
    "anf_degree": payload["minimum_anf_degree_on_valid_rows"],
    "iterations": result.iterations,
    "cuts": result.cuts,
    "elapsed": result.elapsed,
    "message": result.message,
  }))


if __name__ == "__main__":
  main()
