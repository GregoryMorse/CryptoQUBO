#!/usr/bin/env python3
"""Recover the quadratic radix-collision selector in the p=41 catalog leaf.

The two radix sides contain local equal-value rewrites

  left:  (x0,x1,x2) = 001 <-> 110 because 3 = 1 + 2
  right: (y0,y1)    = 10  <-> 01  because 1 = 1.

This audit recovers the catalog's choice on every ambiguous residue, computes
its algebraic normal form, and verifies that both sides use the same
three-input quadratic selector (up to one output complement).  It then
reconstructs the complete 40-row catalog codebook from the selector rules.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache


def bits(word: int, width: int) -> tuple[int, ...]:
  return tuple((word >> index) & 1 for index in range(width))


def residue(word: tuple[int, ...], basis: tuple[int, ...], p: int) -> int:
  return sum(bit * weight for bit, weight in zip(word, basis)) % p


def anf_coefficients(table: dict[tuple[int, ...], int]) -> tuple[int, ...]:
  width = len(next(iter(table)))
  if set(table) != {
      bits(mask, width) for mask in range(1 << width)
  }:
    raise ValueError("selector table does not cover its full Boolean cube")
  values = [table[bits(mask, width)] for mask in range(1 << width)]
  for variable in range(width):
    for mask in range(1 << width):
      if mask & (1 << variable):
        values[mask] ^= values[mask ^ (1 << variable)]
  return tuple(mask for mask, value in enumerate(values) if value)


def monomial(mask: int, names: tuple[str, ...]) -> str:
  if mask == 0:
    return "1"
  return "*".join(
    name for index, name in enumerate(names) if mask & (1 << index)
  )


def evaluate_anf(masks: tuple[int, ...], point: tuple[int, ...]) -> int:
  word = sum(bit << index for index, bit in enumerate(point))
  value = 0
  for mask in masks:
    value ^= int(mask & word == mask)
  return value


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  p = 41
  entry = load_modular_cache(args.cache)[(p, 1, False)]
  left_width, right_width = map(int, entry[:2])
  left_basis, right_basis = tuple(entry[2]), tuple(entry[3])
  if left_basis != (1, 2, 3, 6, 10, 19):
    raise ValueError("the p=41 left radix is not the audited radix")
  if right_basis != (1, 1, 3, 5, 10, 21):
    raise ValueError("the p=41 right radix is not the audited radix")

  selected: dict[tuple[int, int], tuple[int, ...]] = {}
  for left_word, right_word, auxiliary_word in entry[5]:
    if auxiliary_word:
      raise ValueError("the audited catalog leaf must be zero-auxiliary")
    left = bits(left_word, left_width)
    right = bits(right_word, right_width)
    selected[(
      residue(left, left_basis, p), residue(right, right_basis, p)
    )] = left + right
  if len(selected) != p - 1:
    raise ValueError("the catalog leaf is not complete")

  left_table = {}
  right_table4 = {}
  for row in selected.values():
    left, right = row[:left_width], row[left_width:]
    if left[:3] in ((0, 0, 1), (1, 1, 0)):
      left_table[left[3:]] = int(left[:3] == (1, 1, 0))
    if right[:2] in ((1, 0), (0, 1)):
      right_table4[right[2:]] = int(right[:2] == (0, 1))

  left_anf = anf_coefficients(left_table)
  right_anf4 = anf_coefficients(right_table4)
  left_names = ("x3", "x4", "x5")
  right_names4 = ("y2", "y3", "y4", "y5")

  # The right selector ignores y3.  Project it to (y2,y4,y5).
  right_table3 = {
    (point[0], point[2], point[3]): value
    for point, value in right_table4.items() if point[1] == 0
  }
  right_anf3 = anf_coefficients(right_table3)
  right_names3 = ("y2", "y4", "y5")
  right_ignores_y3 = all(
    right_table4[(a, 0, c, d)] == right_table4[(a, 1, c, d)]
    for a in (0, 1) for c in (0, 1) for d in (0, 1)
  )

  shared_core = tuple(mask for mask in right_anf3 if mask) == left_anf
  right_is_complemented_core = (
    0 in right_anf3
    and tuple(mask for mask in right_anf3 if mask) == left_anf
  )

  words_left = [bits(word, left_width) for word in range(1 << left_width)]
  words_right = [bits(word, right_width) for word in range(1 << right_width)]
  by_left = {
    value: tuple(word for word in words_left if residue(word, left_basis, p) == value)
    for value in range(p)
  }
  by_right = {
    value: tuple(word for word in words_right if residue(word, right_basis, p) == value)
    for value in range(p)
  }

  def h(first: int, second: int, third: int) -> int:
    return int(second + third > first)

  # Every nontrivial same-residue pair differs on one of these exact
  # subset-sum identities.  The value is (pivot coordinate, desired pivot
  # bit as a function of the shared coordinates).  The one left mask absent
  # below joins the two noncanonical words in each three-word fiber and is
  # irrelevant to the unique sink.
  left_rules = {
    (1, 1, 1, 0, 0, 0): (0, lambda word: h(word[3], word[4], word[5])),
    (0, 0, 1, 1, 1, 1): (2, lambda word: 1 - word[1]),
    (1, 0, 1, 1, 1, 0): (0, lambda word: 1 - word[1]),
    (1, 1, 1, 1, 0, 0): (0, lambda word: word[5]),
    (1, 1, 1, 1, 1, 0): (0, lambda word: 1 - word[5]),
  }
  right_rules = {
    (1, 1, 0, 0, 0, 0): (0, lambda word: h(word[2], word[4], word[5])),
    (1, 1, 1, 1, 0, 0): (0, lambda word: 1 - word[4]),
    (1, 1, 1, 1, 1, 0): (0, lambda word: 1 - word[5]),
  }

  def canonical_word(
      value: int,
      candidates: tuple[tuple[int, ...], ...],
      rules,
  ) -> tuple[int, ...]:
    losses = {word: 0 for word in candidates}
    for index, first in enumerate(candidates):
      for second in candidates[index + 1:]:
        mask = tuple(a ^ b for a, b in zip(first, second))
        rule = rules.get(mask)
        if rule is None:
          continue
        pivot, desired = rule
        target = desired(first)
        if first[pivot] == target and second[pivot] != target:
          losses[second] += 1
        elif second[pivot] == target and first[pivot] != target:
          losses[first] += 1
        else:
          raise ValueError(f"rule does not orient residue {value}: {mask}")
    sinks = [word for word, loss in losses.items() if loss == 0]
    if len(sinks) != 1:
      raise ValueError(
        f"collision rules leave {len(sinks)} sinks for residue {value}"
      )
    return sinks[0]

  def choose_left(value: int) -> tuple[int, ...]:
    return canonical_word(value, by_left[value], left_rules)

  def choose_right(value: int) -> tuple[int, ...]:
    return canonical_word(value, by_right[value], right_rules)

  reconstructed = {
    (value, pow(value, -1, p)): (
      choose_left(value) + choose_right(pow(value, -1, p))
    )
    for value in range(1, p)
  }
  mismatches = [
    list(semantic) for semantic, row in selected.items()
    if reconstructed.get(semantic) != row
  ]
  complement_violations = []
  for semantic, row in reconstructed.items():
    partner = ((-semantic[0]) % p, (-semantic[1]) % p)
    if reconstructed[partner] != tuple(1 - bit for bit in row):
      complement_violations.append(list(semantic))

  exception_semantics = []
  for semantic, row in selected.items():
    candidates = [
      left + right
      for left in by_left[semantic[0]]
      for right in by_right[semantic[1]]
    ]
    imbalance = lambda candidate: abs(
      sum(candidate[:left_width]) - sum(candidate[left_width:])
    )
    if imbalance(row) != min(map(imbalance, candidates)):
      exception_semantics.append(list(semantic))

  result = {
    "format": "cryptoqubo.p41-collision-selector-audit.v1",
    "modulus": p,
    "left_basis": list(left_basis),
    "right_basis": list(right_basis),
    "left_collision": {
      "identity": "3 = 1 + 2",
      "patterns": [[0, 0, 1], [1, 1, 0]],
      "context": list(left_names),
      "anf_masks": list(left_anf),
      "anf": [monomial(mask, left_names) for mask in left_anf],
      "degree": max(mask.bit_count() for mask in left_anf),
    },
    "right_collision": {
      "identity": "1 = 1",
      "patterns": [[1, 0], [0, 1]],
      "full_context": list(right_names4),
      "full_anf_masks": list(right_anf4),
      "full_anf": [monomial(mask, right_names4) for mask in right_anf4],
      "ignores_y3": right_ignores_y3,
      "reduced_context": list(right_names3),
      "reduced_anf_masks": list(right_anf3),
      "reduced_anf": [monomial(mask, right_names3) for mask in right_anf3],
      "degree": max(mask.bit_count() for mask in right_anf3),
    },
    "shared_selector": {
      "formula": "H(a,b,c) = b xor c xor ab xor ac xor bc",
      "threshold_formula": "H(a,b,c) = 1[b + c > a]",
      "left_is_H": shared_core,
      "right_is_one_xor_H": right_is_complemented_core,
    },
    "collision_rewrite_system": {
      "left_oriented_masks": [list(mask) for mask in left_rules],
      "right_oriented_masks": [list(mask) for mask in right_rules],
      "left_unneeded_nonsink_mask": [1, 1, 0, 1, 1, 1],
      "rule_types": "one shared signed-affine threshold plus affine copies/complements",
    },
    "catalog_rows": len(selected),
    "reconstruction_mismatches": mismatches,
    "catalog_reconstructed_exactly": not mismatches,
    "complement_violations": complement_violations,
    "complement_equivariant": not complement_violations,
    "minimum_imbalance_exception_semantics": sorted(exception_semantics),
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
