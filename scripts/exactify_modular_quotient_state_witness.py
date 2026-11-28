#!/usr/bin/env python3
"""Exactify a fixed trade/state coloring of a bounded-quotient modular leaf."""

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

from compiler.global_exposure_qubo import (
  synthesize_fixed_witness_qubo,
  verify_fixed_witness_qubo,
)


def _bounded_weights(maximum: int) -> tuple[int, ...]:
  if maximum <= 0:
    return ()
  width = maximum.bit_length()
  prefix = tuple(1 << bit for bit in range(width - 1))
  return prefix + (maximum - sum(prefix),)


def _encode_bounded(value: int, weights: tuple[int, ...]) -> tuple[int, ...]:
  if not weights:
    if value:
      raise ValueError("zero-width quotient cannot encode a nonzero value")
    return ()
  prefix = sum(weights[:-1])
  final = int(value > prefix)
  remainder = value - final * weights[-1]
  result = tuple(
    (remainder >> bit) & 1 for bit in range(len(weights) - 1)
  ) + (final,)
  if sum(bit * weight for bit, weight in zip(result, weights)) != value:
    raise AssertionError("bounded quotient encoding failed")
  return result


def _source_record(source: dict, modulus: int) -> dict:
  if "records" not in source:
    return source
  return next(
    record for record in source["records"]
    if int(record["modulus"]) == modulus
  )


def build_columns(
  modulus: int,
  target: int,
  state_bits: int,
  state_witnesses,
):
  width = (modulus - 1).bit_length()
  input_count = 2 * width
  residue_weights = tuple(1 << bit for bit in range(width))
  quotient_weights = _bounded_weights(max(0, modulus - 2))
  state_by_pair = {
    (int(item["x"]), int(item["y"])): int(item["state"])
    if isinstance(item, dict) else int(item[2])
    for item in state_witnesses
  }
  if any(not 0 <= state < (1 << state_bits)
         for state in state_by_pair.values()):
    raise ValueError("state witness exceeds the requested bit width")
  rows = tuple(itertools.product((0, 1), repeat=input_count))

  def values(row):
    return (
      sum(bit * weight for bit, weight in zip(row[:width], residue_weights)),
      sum(bit * weight for bit, weight in zip(row[width:], residue_weights)),
    )

  predicate = []
  care = []
  quotient_columns = [[] for _ in quotient_weights]
  state_columns = [[] for _ in range(state_bits)]
  color_witnesses = []
  for row in rows:
    left, right = values(row)
    cared = left < modulus and right < modulus
    expected = cared and left * right % modulus == target
    care.append(cared)
    predicate.append(expected)
    quotient = min(
      max(0, (left * right - target) // modulus), modulus - 2
    )
    for column, bit in zip(
      quotient_columns, _encode_bounded(quotient, quotient_weights)
    ):
      column.append(bit)
    state = state_by_pair.get((left, right), 0)
    for index, column in enumerate(state_columns):
      column.append((state >> (state_bits - 1 - index)) & 1)
    if expected:
      if (left, right) not in state_by_pair:
        raise ValueError(f"state source misses valid pair {(left, right)}")
      color_witnesses.append((left, right, state))
  return {
    "input_count": input_count,
    "residue_weights": residue_weights,
    "quotient_weights": quotient_weights,
    "predicate": tuple(predicate),
    "care": tuple(care),
    "columns": tuple(
      tuple(column) for column in quotient_columns + state_columns
    ),
    "color_witnesses": tuple(color_witnesses),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--state-bits", type=int, required=True)
  parser.add_argument("--state-source", type=Path, required=True)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--time-limit", type=float, default=3600.0)
  parser.add_argument("--maximum-iterations", type=int, default=20000)
  parser.add_argument("--cut-batch-size", type=int, default=65536)
  parser.add_argument("--eager", action="store_true")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  modulus = int(args.modulus)
  target = int(args.target) % modulus
  state_bits = int(args.state_bits)
  if state_bits < 0:
    parser.error("--state-bits must be nonnegative")
  source = _source_record(
    json.loads(args.state_source.read_text(encoding="utf-8")), modulus
  )
  witnesses = source.get("state_witnesses", source.get("color_witnesses"))
  if witnesses is None:
    raise ValueError("state source contains no state witnesses")
  built = build_columns(modulus, target, state_bits, witnesses)
  result = synthesize_fixed_witness_qubo(
    built["predicate"],
    built["input_count"],
    built["columns"],
    care_mask=built["care"],
    time_limit=float(args.time_limit),
    maximum_iterations=int(args.maximum_iterations),
    cut_batch_size=int(args.cut_batch_size),
    eager_constraints=bool(args.eager),
    threads=int(args.threads),
  )
  payload = {
    "format": "cryptoqubo.modular-quotient-leaf.v1",
    "modulus": modulus,
    "target": target,
    "state_bits": state_bits,
    "residue_weights": built["residue_weights"],
    "quotient_weights": built["quotient_weights"],
    "exponent_weights": (),
    "exponent_positions": (),
    "exponent_linear_masks": None,
    "witness": "four_color",
    "primitive_root": None,
    "exponent_code": None,
    "exponent_offset": 0,
    "scale": None,
    "color_witnesses": built["color_witnesses"],
    "correction_products": (),
    "canonical_binary": True,
    "out_of_range_is_dont_care": True,
    "canonical_quotient": False,
    "input_variables": built["input_count"],
    "auxiliary_variables": len(built["columns"]),
    "fixed_state_source": args.state_source.as_posix(),
    "result": {
      key: value for key, value in asdict(result).items()
      if key != "auxiliary_truth_columns"
    },
  }
  if result.status == "sat":
    valid, message = verify_fixed_witness_qubo(
      built["predicate"], result, care_mask=built["care"]
    )
    if not valid:
      raise AssertionError(message)
    payload["verification"] = message
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(json.dumps({
    "modulus": modulus,
    "state_bits": state_bits,
    "status": result.status,
    "iterations": result.iterations,
    "cuts": result.cuts,
    "message": result.message,
  }), flush=True)


if __name__ == "__main__":
  main()
