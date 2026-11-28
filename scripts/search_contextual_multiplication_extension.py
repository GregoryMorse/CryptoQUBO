#!/usr/bin/env python3
"""Search ``high = low + selector*factor`` with its source operand context."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.alternating_relation_exposure_qubo import (
  search_alternating_relation_qubo,
)
from compiler.multiplication_qubo import _THREE_BY_FOUR_SEVEN_AUX_LABELS


def contextual_extension_problem(
    source_width: int,
    factor_width: int,
    *,
    include_stable_coordinate: bool = False,
    core_state_coordinates: tuple[int, ...] = (),
):
  """Return relation, care mask, and ripple carry columns."""

  if source_width < 1 or factor_width < 2:
    raise ValueError("source width must be positive and factor width >= 2")
  state_coordinates = (
    core_state_coordinates or ((5,) if include_stable_coordinate else ())
  )
  if len(set(state_coordinates)) != len(state_coordinates):
    raise ValueError("core state coordinates must be unique")
  if any(not 0 <= coordinate < 7 for coordinate in state_coordinates):
    raise ValueError("core state coordinate is outside 0..6")
  if state_coordinates and (source_width, factor_width) != (3, 4):
    raise ValueError("checked-in core state is defined for the 3x4 core")
  input_count = source_width + 3 * factor_width + 2 + len(state_coordinates)
  table = []
  care = []
  carry_columns = [list() for _ in range(factor_width - 1)]
  for row in range(1 << input_count):
    shift = input_count
    shift -= source_width
    source = (row >> shift) & ((1 << source_width) - 1)
    shift -= factor_width
    factor = (row >> shift) & ((1 << factor_width) - 1)
    state_values = []
    for _coordinate in state_coordinates:
      shift -= 1
      state_values.append((row >> shift) & 1)
    shift -= 1
    selector = (row >> shift) & 1
    shift -= factor_width
    low = (row >> shift) & ((1 << factor_width) - 1)
    high = row & ((1 << (factor_width + 1)) - 1)
    table.append(low + selector * factor == high)
    expected_label = (
      _THREE_BY_FOUR_SEVEN_AUX_LABELS[16 * source + factor]
      if state_coordinates else 0
    )
    care.append(
      low == (source * factor) >> source_width
      and all(
        value == ((expected_label >> (6 - coordinate)) & 1)
        for value, coordinate in zip(state_values, state_coordinates)
      )
    )
    carry = 0
    for bit in range(factor_width - 1):
      carry = (
        ((low >> bit) & 1)
        + selector * ((factor >> bit) & 1)
        + carry
      ) >> 1
      carry_columns[bit].append(carry)
  return tuple(table), tuple(care), tuple(map(tuple, carry_columns))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--source-width", type=int, default=3)
  parser.add_argument("--factor-width", type=int, default=4)
  parser.add_argument("--auxiliaries", type=int, choices=(1, 2), required=True)
  parser.add_argument("--omit-carry", type=int, default=0)
  parser.add_argument("--carry-index", type=int, default=0)
  parser.add_argument("--random-codebook", action="store_true")
  parser.add_argument("--include-stable-coordinate", action="store_true")
  parser.add_argument("--core-state-coordinates", default="")
  parser.add_argument("--time-limit", type=float, default=3600)
  parser.add_argument("--iterations", type=int, default=500)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  coordinates = tuple(
    int(value) for value in args.core_state_coordinates.split(",") if value
  )
  table, care, carries = contextual_extension_problem(
    args.source_width,
    args.factor_width,
    include_stable_coordinate=args.include_stable_coordinate,
    core_state_coordinates=coordinates,
  )
  if args.random_codebook:
    initial = None
  elif args.auxiliaries == 1:
    initial = (carries[args.carry_index],)
  else:
    initial = tuple(
      column for index, column in enumerate(carries)
      if index != args.omit_carry
    )
    if len(initial) != args.auxiliaries:
      raise ValueError("carry projection does not match auxiliary count")

  def report(event) -> None:
    print(json.dumps(event), flush=True)

  result = search_alternating_relation_qubo(
    table,
    args.source_width + 3 * args.factor_width + 2
    + len(coordinates or ((5,) if args.include_stable_coordinate else ())),
    args.auxiliaries,
    initial_auxiliary_truth_columns=initial,
    care_mask=care,
    time_limit=args.time_limit,
    maximum_iterations=args.iterations,
    initial_rows=8192,
    separation_batch_size=8192,
    separation_rounds_per_iteration=2,
    perturb_groups=32,
    top_k=8,
    seed=args.seed,
    progress=report,
  )
  payload = {
    "format": "cryptoqubo.contextual-multiplication-extension.v1",
    "source_width": args.source_width,
    "factor_width": args.factor_width,
    "auxiliaries": args.auxiliaries,
    "omitted_carry": args.omit_carry if args.auxiliaries == 2 else None,
    "carry_index": args.carry_index if args.auxiliaries == 1 else None,
    "random_codebook": args.random_codebook,
    "include_stable_coordinate": args.include_stable_coordinate,
    "core_state_coordinates": list(coordinates),
    "seed": args.seed,
    **asdict(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(args.output)


if __name__ == "__main__":
  main()
