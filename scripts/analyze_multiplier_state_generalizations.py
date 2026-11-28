#!/usr/bin/env python3
"""Test transformed and shifted canonical states against exact zero fibers."""

from __future__ import annotations

from itertools import product
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import evaluate_qubo as evaluate_atom_qubo
from compiler.multiplication_qubo import (
  three_by_four_seven_aux_qubo,
  three_by_three_four_aux_qubo,
)
from sat_qubo.multiplication_qubo import evaluate_qubo_encoding
from scripts.search_canonical_multiplication_state import canonical_state


DROP4 = ROOT / "research_results/multiplication_tiles/mul3x4_seven_drop4_server.json"


def reverse3(value: int) -> int:
  return ((value & 1) << 2) | (value & 2) | ((value >> 2) & 1)


TRANSFORMS = {
  "identity": lambda value: value,
  "reverse": reverse3,
  "complement": lambda value: value ^ 7,
  "reverse_complement": lambda value: reverse3(value) ^ 7,
}


def zero_label_samples(
    coefficients,
    second_width: int,
    auxiliary_count: int,
    *,
    atom_order: bool,
) -> dict[int, set[tuple[int, int]]]:
  semantic_count = 2 * (3 + second_width)
  result: dict[int, set[tuple[int, int]]] = {}
  for first in range(8):
    for second in range(1 << second_width):
      row = int(
        f"{first:03b}{second:0{second_width}b}"
        f"{first * second:0{3 + second_width}b}",
        2,
      )
      original = tuple((row >> shift) & 1 for shift in reversed(range(semantic_count)))
      for auxiliary in product((0, 1), repeat=auxiliary_count):
        energy = (
          evaluate_atom_qubo(coefficients, original + auxiliary)
          if atom_order else
          evaluate_qubo_encoding(coefficients, original, auxiliary)
        )
        if energy == 0:
          label = sum(
            bit << (auxiliary_count - 1 - index)
            for index, bit in enumerate(auxiliary)
          )
          result.setdefault(label, set()).add((first, second))
  return result


def intrinsic(
    fibers: dict[int, set[tuple[int, int]]],
    function,
) -> bool:
  return all(
    len({function(first, second) for first, second in samples}) == 1
    for samples in fibers.values()
  )


def main() -> None:
  q33 = three_by_three_four_aux_qubo()
  checked = three_by_four_seven_aux_qubo()
  fibers = {
    "3x3": zero_label_samples(q33.coefficients, 3, 4, atom_order=False),
    "3x4_checked": zero_label_samples(
      checked.coefficients, 4, 7, atom_order=False
    ),
  }
  if DROP4.exists():
    payload = json.loads(DROP4.read_text(encoding="utf-8"))
    fibers["3x4_independent"] = zero_label_samples(
      payload["encoding"]["coefficients"], 4, 7, atom_order=True
    )

  candidates = []
  for offset in (0, 1):
    for swap in (False, True):
      for first_name, first_transform in TRANSFORMS.items():
        for second_name, second_transform in TRANSFORMS.items():
          def state(first, second, *, _offset=offset, _swap=swap,
                    _first=first_transform, _second=second_transform):
            left = _first(first)
            right = _second((second >> _offset) & 7)
            return canonical_state(right, left) if _swap else canonical_state(left, right)

          availability = {
            name: (
              offset == 0 and intrinsic(samples, state)
              if name == "3x3" else intrinsic(samples, state)
            )
            for name, samples in fibers.items()
          }
          values = {
            state(first, second)
            for first in range(8) for second in range(16)
          }
          candidates.append({
            "offset": offset,
            "swap": swap,
            "first_transform": first_name,
            "second_transform": second_name,
            "state_values": sorted([list(value) for value in values]),
            "intrinsic": availability,
            "intrinsic_all_3x4": all(
              value for name, value in availability.items() if name != "3x3"
            ),
            "intrinsic_cross_width": (
              offset == 0 and all(availability.values())
            ),
          })

  cross_width = [candidate for candidate in candidates if candidate["intrinsic_cross_width"]]
  all_q7 = [candidate for candidate in candidates if candidate["intrinsic_all_3x4"]]
  print(json.dumps({
    "format": "cryptoqubo.multiplier-state-generalizations.v1",
    "tested_candidates": len(candidates),
    "cross_width_intrinsic": cross_width,
    "all_q7_intrinsic": all_q7,
  }, indent=2))


if __name__ == "__main__":
  main()
