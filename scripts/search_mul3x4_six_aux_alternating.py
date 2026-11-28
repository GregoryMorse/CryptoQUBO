#!/usr/bin/env python3
"""Compress an exact seven-bit 3x4 multiplier codebook to six bits."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import random
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.alternating_relation_exposure_qubo import (
  search_alternating_relation_qubo,
)
from compiler.multiplication_qubo import (
  _THREE_BY_FOUR_SEVEN_AUX_LABELS,
  make_rectangular_multiplication_relation,
  three_by_four_seven_aux_masks,
)


def _project_label(label: int, omitted_coordinate: int) -> int:
  bits = [(label >> (6 - index)) & 1 for index in range(7)]
  bits.pop(omitted_coordinate)
  return sum(bit << (5 - index) for index, bit in enumerate(bits))


def six_bit_perfect_hash(
  omitted_coordinate: int,
  seed: int,
) -> dict[int, int]:
  """Injectively repair a six-bit projection of the 41 used state labels.

  A direct coordinate deletion can collide two valid seven-bit states.  Keep
  one member of every collision at its projected label and move only the
  remaining members to nearby unused labels.  Random tie-breaking supplies
  distinct low-distortion starts without surrendering the known state count.
  """

  if not 0 <= omitted_coordinate < 7:
    raise ValueError("omitted coordinate must be in 0..6")
  generator = random.Random(seed)
  labels = sorted(set(_THREE_BY_FOUR_SEVEN_AUX_LABELS))
  groups: dict[int, list[int]] = {}
  for label in labels:
    groups.setdefault(_project_label(label, omitted_coordinate), []).append(label)
  mapping: dict[int, int] = {}
  moved: list[tuple[int, int]] = []
  for projected, members in sorted(groups.items()):
    members = list(members)
    generator.shuffle(members)
    mapping[members[0]] = projected
    moved.extend((member, projected) for member in members[1:])
  unused = set(range(64)) - set(mapping.values())
  generator.shuffle(moved)
  for label, projected in moved:
    distances = {
      candidate: (candidate ^ projected).bit_count()
      for candidate in unused
    }
    minimum = min(distances.values())
    choices = sorted(
      candidate for candidate, distance in distances.items()
      if distance == minimum
    )
    replacement = generator.choice(choices)
    mapping[label] = replacement
    unused.remove(replacement)
  if len(mapping) != 41 or len(set(mapping.values())) != 41:
    raise AssertionError("the repaired six-bit state map is not injective")
  return mapping


def six_perfect_hash_seed(
  omitted_coordinate: int,
  seed: int,
) -> tuple[tuple[int, ...], ...]:
  """Return six truth columns seeded by an injective 41-state remapping."""

  source_columns = tuple(
    tuple((mask >> row) & 1 for row in range(1 << 14))
    for mask in three_by_four_seven_aux_masks()
  )
  mapping = six_bit_perfect_hash(omitted_coordinate, seed)
  result = [[] for _ in range(6)]
  for row in range(1 << 14):
    source = sum(source_columns[index][row] << (6 - index) for index in range(7))
    target = mapping.get(source, _project_label(source, omitted_coordinate))
    for index in range(6):
      result[index].append((target >> (5 - index)) & 1)
  return tuple(tuple(column) for column in result)


def six_column_seed(
  omitted_coordinate: int,
  certificate: Path | None = None,
  direction: int | None = None,
  shear_event: tuple[int, int] | None = None,
  shear_coordinates: tuple[int, ...] = (),
) -> tuple[tuple[int, ...], ...]:
  if not 0 <= omitted_coordinate < 7:
    raise ValueError("omitted coordinate must be in 0..6")
  if certificate is None:
    columns = tuple(
      tuple((mask >> row) & 1 for row in range(1 << 14))
      for mask in three_by_four_seven_aux_masks()
    )
  else:
    payload = json.loads(certificate.read_text(encoding="utf-8"))
    columns = tuple(
      tuple(map(int, column))
      for column in payload["encoding"]["auxiliary_truth_columns"]
    )
    if len(columns) != 7 or any(len(column) != 1 << 14 for column in columns):
      raise ValueError("certificate does not contain a seven-bit 3x4 codebook")
  if shear_event is not None:
    first, second = shear_event
    if not 0 <= first < 8 or not 0 <= second < 16:
      raise ValueError("shear event is outside the 3x4 operand domain")
    if any(not 0 <= coordinate < 7 for coordinate in shear_coordinates):
      raise ValueError("shear coordinate is outside 0..6")
    row = int(f"{first:03b}{second:04b}{first * second:07b}", 2)
    mutable = [list(column) for column in columns]
    for coordinate in shear_coordinates:
      mutable[coordinate][row] ^= 1
    columns = tuple(tuple(column) for column in mutable)
  if direction is None:
    return tuple(
      column for index, column in enumerate(columns)
      if index != omitted_coordinate
    )
  if not 1 <= direction < 1 << 7:
    raise ValueError("quotient direction must be a nonzero seven-bit value")
  direction_bits = tuple(
    (direction >> (6 - index)) & 1 for index in range(7)
  )
  pivot = direction_bits.index(1)
  return tuple(
    tuple(
      value ^ (direction_bits[index] & pivot_value)
      for value, pivot_value in zip(column, columns[pivot])
    )
    for index, column in enumerate(columns)
    if index != pivot
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--certificate", type=Path)
  parser.add_argument("--omit", type=int, required=True)
  parser.add_argument("--direction", type=lambda value: int(value, 0))
  parser.add_argument("--perfect-hash", action="store_true")
  parser.add_argument("--stable-separation", action="store_true")
  parser.add_argument("--shear-first", type=int)
  parser.add_argument("--shear-second", type=int)
  parser.add_argument(
    "--shear-coordinates",
    type=lambda text: tuple(int(value) for value in text.split(",") if value),
    default=(),
  )
  parser.add_argument("--time-limit", type=float, default=3600)
  parser.add_argument("--iterations", type=int, default=300)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  shear_supplied = args.shear_first is not None or args.shear_second is not None
  if shear_supplied != (
      args.shear_first is not None and args.shear_second is not None
  ):
    parser.error("--shear-first and --shear-second must be supplied together")
  if bool(args.shear_coordinates) != shear_supplied:
    parser.error("a shear event and --shear-coordinates must be supplied together")

  def report(event) -> None:
    print(json.dumps(event), flush=True)

  result = search_alternating_relation_qubo(
    make_rectangular_multiplication_relation(3, 4),
    14,
    6,
    initial_auxiliary_truth_columns=(
      six_perfect_hash_seed(args.omit, args.seed)
      if args.perfect_hash else
      six_column_seed(
        args.omit,
        args.certificate,
        args.direction,
        (
          (args.shear_first, args.shear_second)
          if shear_supplied else None
        ),
        args.shear_coordinates,
      )
    ),
    time_limit=args.time_limit,
    maximum_iterations=args.iterations,
    initial_rows=8192,
    separation_batch_size=8192,
    separation_rounds_per_iteration=2,
    perturb_groups=16,
    top_k=8,
    seed=args.seed,
    stable_separation=args.stable_separation,
    progress=report,
  )
  payload = {
    "format": "cryptoqubo.mul3x4-six-aux-alternating.v1",
    "relation": "unsigned-3-by-4-multiplication",
    "auxiliaries": 6,
    "seed_certificate": None if args.certificate is None else str(args.certificate),
    "omitted_coordinate": args.omit,
    "quotient_direction": args.direction,
    "perfect_hash_seed": args.perfect_hash,
    "stable_separation": args.stable_separation,
    "shear_event": (
      [args.shear_first, args.shear_second] if shear_supplied else None
    ),
    "shear_coordinates": list(args.shear_coordinates),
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
