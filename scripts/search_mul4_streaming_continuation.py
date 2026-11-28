#!/usr/bin/env python3
"""Search the high-column continuation of the exact low-three-bit stream.

The checked-in low-three-column QUBO exposes product bits 0..2 with the exact
five-state GF(2) quotient (or, for provenance, its six-state mined parent).
This script searches only the remaining relation

``high = (a*b) >> 3``

on the reachable low-core state set. With the default five-state core, a
continuation using ``t`` new auxiliaries gives a complete 4x4 multiplier with
``5+t`` internal variables.
"""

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
from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo
from compiler.multiplication_qubo import _THREE_BY_FOUR_SEVEN_AUX_LABELS


_LOW_TILE_WITNESS_NAMES = ("a0*b1", "a0*b2", "a1*b1", "a2*b0")
_FIVE_STATE_NAMES = (
  "carry3.b0",
  "a0*b1 ^ carry3.b1",
  "a0*b2 ^ carry3.b1",
  "a1*b1",
  "a2*b0 ^ carry3.b1",
)


def sparse_operand_shear(
  columns: tuple[tuple[int, ...], ...],
  input_count: int,
  first: int,
  second: int,
  coordinates: tuple[int, ...],
  *,
  operand_bits: int = 3,
) -> tuple[tuple[int, ...], ...]:
  """XOR a rare low-operand event into selected codebook coordinates.

  The first eight semantic inputs are the two four-bit operands.  Using three
  operand bits transfers the sparse 3x3 gauges to every matching 4x4 boundary
  case; four bits addresses one exact 4x4 operand pair.
  """

  if operand_bits not in (3, 4):
    raise ValueError("operand_bits must be 3 or 4")
  if len(set(coordinates)) != len(coordinates):
    raise ValueError("shear coordinates must be unique")
  if any(not 0 <= coordinate < len(columns) for coordinate in coordinates):
    raise ValueError("a shear coordinate is outside the codebook")
  limit = 1 << operand_bits
  if not 0 <= first < limit or not 0 <= second < limit:
    raise ValueError("a shear operand is outside the selected bit width")
  if any(len(column) != 1 << input_count for column in columns):
    raise ValueError("a codebook column has the wrong truth-table length")

  mask = limit - 1
  selected = set(coordinates)
  sheared = []
  for coordinate, column in enumerate(columns):
    if coordinate not in selected:
      sheared.append(column)
      continue
    values = []
    for row, value in enumerate(column):
      left = row >> (input_count - 4) & 15
      right = row >> (input_count - 8) & 15
      event = (left & mask) == first and (right & mask) == second
      values.append(value ^ int(event))
    sheared.append(tuple(values))
  return tuple(sheared)


def mul4_streaming_continuation_problem(
  state_coordinates: tuple[int, ...] = (),
  *,
  include_candidates: bool = True,
):
  """Return the 15-input high relation, care set, and structural seeds.

  Input order is ``a[4], b[4], carry3[2], high[5]``, with every integer
  encoded most-significant bit first in the truth-table index.  Candidate
  columns are ordinary carry bits/thresholds and high-column partial products;
  they seed latent-codebook search but impose no restriction on the result.
  """

  if len(set(state_coordinates)) != len(state_coordinates):
    raise ValueError("state coordinates must be unique")
  if any(not 0 <= coordinate < 4 for coordinate in state_coordinates):
    raise ValueError("a low-tile witness coordinate is outside 0..3")
  input_count = 15 + len(state_coordinates)
  table = []
  care = []
  raw_candidates: dict[str, list[int]] = {}

  def append(name: str, value: int) -> None:
    if not include_candidates:
      return
    raw_candidates.setdefault(name, []).append(int(bool(value)))

  for row in range(1 << input_count):
    shift = input_count
    shift -= 4
    first = (row >> shift) & 0b1111
    shift -= 4
    second = (row >> shift) & 0b1111
    shift -= 2
    carry3 = (row >> shift) & 0b11
    supplied_state = []
    for _coordinate in state_coordinates:
      shift -= 1
      supplied_state.append((row >> shift) & 1)
    high = row & 0b11111
    low_total = sum(
      (
        ((first >> left) & 1) & ((second >> right) & 1)
      ) << (left + right)
      for left in range(4)
      for right in range(4)
      if left + right < 3
    )
    table.append(high == (first * second) >> 3)
    low_first = first & 0b111
    low_second = second & 0b111
    expected_state = (
      (low_first & 1) & ((low_second >> 1) & 1),
      (low_first & 1) & ((low_second >> 2) & 1),
      ((low_first >> 1) & 1) & ((low_second >> 1) & 1),
      ((low_first >> 2) & 1) & (low_second & 1),
    )
    state_matches = all(
      value == expected_state[coordinate]
      or (
        coordinate == 1
        and low_first == low_second == 7
        and value == 0
      )
      for value, coordinate in zip(supplied_state, state_coordinates)
    )
    care.append(carry3 == low_total >> 3 and state_matches)

    carry = carry3
    for column in range(3, 7):
      total = carry + sum(
        ((first >> left) & 1) & ((second >> right) & 1)
        for left in range(4)
        for right in range(4)
        if left + right == column
      )
      carry = total >> 1
      if column < 6:
        # Every named candidate must receive one value on every semantic row.
        # Two bits cover the complete reachable carry range in these columns.
        for bit in range(2):
          append(f"carry_after_{column}.b{bit}", carry >> bit & 1)
        for threshold in range(1, 4):
          append(f"carry_after_{column}>={threshold}", carry >= threshold)
    for left in range(4):
      for right in range(4):
        if left + right >= 3:
          append(
            f"a{left}*b{right}",
            ((first >> left) & 1) & ((second >> right) & 1),
          )

  # Remove constants and exact duplicates while preserving readable names.
  candidates: list[tuple[str, tuple[int, ...]]] = []
  seen: set[tuple[int, ...]] = set()
  for name, values in raw_candidates.items():
    column = tuple(values)
    if not any(column) or all(column) or column in seen:
      continue
    seen.add(column)
    candidates.append((name, column))
  return tuple(table), tuple(care), tuple(candidates)


def mul4_five_state_continuation_problem(
  state_coordinates: tuple[int, ...] = (),
  *,
  include_candidates: bool = True,
  include_learned_candidates: bool = False,
):
  """Return the high continuation conditioned on the rank-five core state."""

  if len(set(state_coordinates)) != len(state_coordinates):
    raise ValueError("state coordinates must be unique")
  if any(not 0 <= coordinate < 5 for coordinate in state_coordinates):
    raise ValueError("a five-state coordinate is outside 0..4")
  input_count = 13 + len(state_coordinates)
  table = []
  care = []
  raw_candidates: dict[str, list[int]] = {}

  def append(name: str, value: int) -> None:
    if include_candidates:
      raw_candidates.setdefault(name, []).append(int(bool(value)))

  for row in range(1 << input_count):
    shift = input_count
    shift -= 4
    first = (row >> shift) & 15
    shift -= 4
    second = (row >> shift) & 15
    supplied = []
    for _coordinate in state_coordinates:
      shift -= 1
      supplied.append((row >> shift) & 1)
    high = row & 31
    table.append(high == (first * second) >> 3)

    low_first = first & 7
    low_second = second & 7
    low_total = sum(
      (
        ((low_first >> left) & 1) & ((low_second >> right) & 1)
      ) << (left + right)
      for left in range(3)
      for right in range(3)
      if left + right < 3
    )
    carry = low_total >> 3
    carry1 = carry >> 1 & 1
    expected = (
      carry & 1,
      ((low_first & 1) & (low_second >> 1 & 1)) ^ carry1,
      ((low_first & 1) & (low_second >> 2 & 1)) ^ carry1,
      (low_first >> 1 & 1) & (low_second >> 1 & 1),
      ((low_first >> 2 & 1) & (low_second & 1)) ^ carry1,
    )
    supplied_by_coordinate = dict(zip(state_coordinates, supplied))
    care.append(all(
      value == expected[coordinate]
      for coordinate, value in supplied_by_coordinate.items()
    ))

    high_carry = carry
    for column in range(3, 7):
      total = high_carry + sum(
        ((first >> left) & 1) & ((second >> right) & 1)
        for left in range(4)
        for right in range(4)
        if left + right == column
      )
      high_carry = total >> 1
      if column < 6:
        for bit in range(2):
          append(f"carry_after_{column}.b{bit}", high_carry >> bit & 1)
        for threshold in range(1, 4):
          append(f"carry_after_{column}>={threshold}", high_carry >= threshold)
    for left in range(4):
      for right in range(4):
        if left + right >= 3:
          append(
            f"a{left}*b{right}",
            ((first >> left) & 1) & ((second >> right) & 1),
          )
    if include_learned_candidates:
      forward = _THREE_BY_FOUR_SEVEN_AUX_LABELS[
        16 * (first & 7) + second
      ]
      reverse = _THREE_BY_FOUR_SEVEN_AUX_LABELS[
        16 * (second & 7) + first
      ]
      for coordinate in range(7):
        shift = 6 - coordinate
        append(f"mul3x4(a_low,b).s{coordinate}", forward >> shift & 1)
        append(f"mul3x4(b_low,a).s{coordinate}", reverse >> shift & 1)

  candidates = []
  seen = set()
  for name, values in raw_candidates.items():
    column = tuple(values)
    if not any(column) or all(column) or column in seen:
      continue
    seen.add(column)
    candidates.append((name, column))
  return tuple(table), tuple(care), tuple(candidates)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--auxiliaries", type=int, choices=(0, 1, 2), required=True)
  parser.add_argument("--core", choices=("six", "five"), default="five")
  parser.add_argument(
    "--candidate-indices",
    default="",
    help="comma-separated structural candidate indices used as the initial codebook",
  )
  parser.add_argument(
    "--state-coordinates",
    default="",
    help="comma-separated existing low-tile witness coordinates 0..3",
  )
  parser.add_argument("--list-candidates", action="store_true")
  parser.add_argument("--include-learned-candidates", action="store_true")
  parser.add_argument("--time-limit", type=float, default=1800)
  parser.add_argument("--iterations", type=int, default=500)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--stable-separation", action="store_true")
  parser.add_argument("--separation-rounds", type=int, default=2)
  parser.add_argument(
    "--shear-event",
    default="",
    help="comma-separated operand pair XORed into selected seed coordinates",
  )
  parser.add_argument(
    "--shear-coordinates",
    default="",
    help="comma-separated auxiliary coordinates changed by --shear-event",
  )
  parser.add_argument("--shear-operand-bits", type=int, choices=(3, 4), default=3)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  state_coordinates = tuple(
    int(value) for value in args.state_coordinates.split(",") if value
  )
  if args.core == "five":
    table, care, candidates = mul4_five_state_continuation_problem(
      state_coordinates,
      include_candidates=bool(args.candidate_indices) or args.list_candidates,
      include_learned_candidates=args.include_learned_candidates,
    )
    input_count = 13 + len(state_coordinates)
    core_state_variables = 5
    state_names = _FIVE_STATE_NAMES
  else:
    table, care, candidates = mul4_streaming_continuation_problem(
      state_coordinates,
      include_candidates=bool(args.candidate_indices) or args.list_candidates,
    )
    input_count = 15 + len(state_coordinates)
    core_state_variables = 6
    state_names = _LOW_TILE_WITNESS_NAMES
  if args.list_candidates:
    for index, (name, _column) in enumerate(candidates):
      print(f"{index}: {name}")
    if args.output is None:
      return
  if args.output is None:
    parser.error("--output is required unless only --list-candidates is used")

  indices = tuple(
    int(value) for value in args.candidate_indices.split(",") if value
  )
  if indices and len(indices) != args.auxiliaries:
    parser.error("candidate count must equal --auxiliaries")
  if any(not 0 <= index < len(candidates) for index in indices):
    parser.error("a candidate index is out of range")
  initial = tuple(candidates[index][1] for index in indices) or None
  shear_event = tuple(
    int(value) for value in args.shear_event.split(",") if value
  )
  shear_coordinates = tuple(
    int(value) for value in args.shear_coordinates.split(",") if value
  )
  if bool(shear_event) != bool(shear_coordinates):
    parser.error("--shear-event and --shear-coordinates must be used together")
  if shear_event and len(shear_event) != 2:
    parser.error("--shear-event must contain exactly two operands")
  if shear_event and initial is None:
    parser.error("a sparse shear requires --candidate-indices")
  if shear_event:
    initial = sparse_operand_shear(
      initial,
      input_count,
      shear_event[0],
      shear_event[1],
      shear_coordinates,
      operand_bits=args.shear_operand_bits,
    )

  if args.auxiliaries == 0:
    result = synthesize_fixed_witness_qubo(
      table,
      input_count,
      (),
      care_mask=care,
      time_limit=args.time_limit,
      maximum_iterations=args.iterations,
      cut_batch_size=8192,
    )
  else:
    def report(event) -> None:
      print(json.dumps(event), flush=True)

    result = search_alternating_relation_qubo(
      table,
      input_count,
      args.auxiliaries,
      initial_auxiliary_truth_columns=initial,
      care_mask=care,
      time_limit=args.time_limit,
      maximum_iterations=args.iterations,
      initial_rows=8192,
      separation_batch_size=8192,
      separation_rounds_per_iteration=args.separation_rounds,
      perturb_groups=32,
      top_k=8,
      seed=args.seed,
      threads=args.threads,
      stable_separation=args.stable_separation,
      progress=report,
    )
  payload = {
    "format": "cryptoqubo.mul4-streaming-continuation.v1",
    "relation": "high5 = (a4*b4) >> 3 on the exact reachable low-core state set",
    "low_tile_state_variables": core_state_variables,
    "continuation_auxiliaries": args.auxiliaries,
    "complete_mul4_internal_variables": core_state_variables + args.auxiliaries,
    "low_tile_witness_coordinates": list(state_coordinates),
    "low_tile_witness_names": [
      state_names[index] for index in state_coordinates
    ],
    "candidate_indices": list(indices),
    "candidate_names": [candidates[index][0] for index in indices],
    "seed": args.seed,
    "include_learned_candidates": args.include_learned_candidates,
    "stable_separation": args.stable_separation,
    "separation_rounds": args.separation_rounds,
    "shear_event": list(shear_event),
    "shear_coordinates": list(shear_coordinates),
    "shear_operand_bits": args.shear_operand_bits,
    **asdict(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(args.output)


if __name__ == "__main__":
  main()
