#!/usr/bin/env python3
"""Search compact QUBOs for ``L + b*A = H`` width-extension macros."""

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


def make_extension_relation(width: int):
  """Return the big-endian relation ``low + selector*factor = high``."""

  if width < 1:
    raise ValueError("width must be positive")

  def relation(*bits):
    if len(bits) != 3 * width + 2:
      raise TypeError(f"expected {3 * width + 2} bits")
    factor = sum(int(bits[index]) << (width - 1 - index)
                 for index in range(width))
    selector = int(bits[width])
    low = sum(int(bits[width + 1 + index]) << (width - 1 - index)
              for index in range(width))
    high = sum(int(bits[2 * width + 1 + index]) << (width - index)
               for index in range(width + 1))
    return low + selector * factor == high

  return relation


def extension_care_mask(
    width: int, *, source_width: int | None = None
) -> tuple[bool, ...]:
  """Mark interfaces reachable from a width-by-width low product core."""

  source = width if source_width is None else source_width
  if not 1 <= source <= width:
    raise ValueError("source width must be in 1..width")
  reachable = {
    (factor, (factor * chunk) >> source)
    for factor in range(1 << width)
    for chunk in range(1 << source)
  }
  input_count = 3 * width + 2
  care = []
  for row in range(1 << input_count):
    factor = row >> (2 * width + 2)
    low = (row >> (width + 1)) & ((1 << width) - 1)
    care.append((factor, low) in reachable)
  return tuple(care)


def carry_seed(width: int, carry_index: int) -> tuple[tuple[int, ...], ...]:
  """Return one ordinary ripple carry as an initial one-bit codebook."""

  if not 0 <= carry_index < width - 1:
    raise ValueError("carry index is outside the internal ripple carries")
  input_count = 3 * width + 2
  column = [0] * (1 << input_count)
  for factor in range(1 << width):
    for selector in range(2):
      for low in range(1 << width):
        high = low + selector * factor
        carry = 0
        carries = []
        for bit in range(width - 1):
          carry = (
            ((low >> bit) & 1)
            + selector * ((factor >> bit) & 1)
            + carry
          ) >> 1
          carries.append(carry)
        row = int(
          f"{factor:0{width}b}{selector:b}{low:0{width}b}"
          f"{high:0{width + 1}b}",
          2,
        )
        column[row] = carries[carry_index]
  return (tuple(column),)


def carry_projection_seed(
    width: int, auxiliary_count: int, omitted_carry: int
) -> tuple[tuple[int, ...], ...]:
  """Project the ripple-carry code to the requested coordinate count."""

  if auxiliary_count != width - 2:
    raise ValueError("carry projection deletes exactly one ripple carry")
  if not 0 <= omitted_carry < width - 1:
    raise ValueError("omitted carry is outside the ripple code")
  return tuple(
    carry_seed(width, index)[0]
    for index in range(width - 1)
    if index != omitted_carry
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--width", type=int, default=3)
  parser.add_argument("--auxiliaries", type=int, choices=(0, 1, 2), required=True)
  parser.add_argument("--initial", choices=("carry", "random"), default="carry")
  parser.add_argument("--carry-index", type=int, default=0)
  parser.add_argument("--omit-carry", type=int, default=0)
  parser.add_argument("--source-width", type=int)
  parser.add_argument("--reachable-low-only", action="store_true")
  parser.add_argument("--time-limit", type=float, default=1800)
  parser.add_argument("--iterations", type=int, default=300)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  relation = make_extension_relation(args.width)
  care = (
    extension_care_mask(args.width, source_width=args.source_width)
    if args.reachable_low_only else None
  )
  input_count = 3 * args.width + 2
  if args.auxiliaries == 0:
    result = synthesize_fixed_witness_qubo(
      relation,
      input_count,
      (),
      time_limit=args.time_limit,
      maximum_iterations=2000,
      cut_batch_size=4096,
      care_mask=care,
    )
  else:
    if args.initial == "random":
      initial = None
    elif args.auxiliaries == 1:
      initial = carry_seed(args.width, args.carry_index)
    else:
      initial = carry_projection_seed(
        args.width, args.auxiliaries, args.omit_carry
      )

    def report(event) -> None:
      print(json.dumps(event), flush=True)

    result = search_alternating_relation_qubo(
      relation,
      input_count,
      args.auxiliaries,
      initial_auxiliary_truth_columns=initial,
      time_limit=args.time_limit,
      maximum_iterations=args.iterations,
      initial_rows=4096,
      separation_batch_size=4096,
      separation_rounds_per_iteration=2,
      perturb_groups=32,
      top_k=2,
      seed=args.seed,
      progress=report,
      care_mask=care,
    )

  payload = {
    "format": "cryptoqubo.multiplication-extension-macro.v1",
    "relation": "low + selector*factor = high",
    "width": args.width,
    "auxiliaries": args.auxiliaries,
    "initial": args.initial if args.auxiliaries else None,
    "carry_index": args.carry_index if args.auxiliaries else None,
    "omitted_carry": (
      args.omit_carry if args.auxiliaries > 1 else None
    ),
    "source_width": args.source_width,
    "reachable_low_only": args.reachable_low_only,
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
