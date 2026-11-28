#!/usr/bin/env python3
"""Audit the learned 3x3 -> 3x4 multiplication-codebook transition.

The auxiliary names chosen by a nonlinear quotient search are arbitrary.  This
script therefore compares every GF(2) linear combination of the learned
coordinates, rather than comparing coordinate numbers.  It reports:

* the affine intersection of the 3x3 codebook with the b3=0 face of 3x4;
* the subspace of 3x4 state which is invariant when the new multiplier bit b3
  is toggled; and
* the algebraic-normal-form complexity of every genuinely new-column delta.

This is a structural audit, not a proof that XOR changes of auxiliary basis are
free in a QUBO.  Its purpose is to expose candidate state coordinates for an
exact nonnegative transition tile.
"""

from __future__ import annotations

import json
from itertools import combinations
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.multiplication_qubo import (
  _THREE_BY_FOUR_SEVEN_AUX_LABELS,
  _THREE_BY_THREE_FOUR_AUX_LABELS,
)


VARIABLES = ("a0", "a1", "a2", "b0", "b1", "b2")
ROW_COUNT = 64
ONE = (1 << ROW_COUNT) - 1


def face_labels_33(*, transpose: bool = False) -> tuple[int, ...]:
  return tuple(
    _THREE_BY_THREE_FOUR_AUX_LABELS[8 * (b if transpose else a) + (a if transpose else b)]
    for a in range(8) for b in range(8)
  )


def face_labels_34(*, transpose: bool = False) -> tuple[int, ...]:
  """Return the 3x4 certificate on a 3x3 face in either operand order."""

  return tuple(
    _THREE_BY_FOUR_SEVEN_AUX_LABELS[
      16 * (b if transpose else a) + (a if transpose else b)
    ]
    for a in range(8) for b in range(8)
  )


def dependency_summary(source: tuple[int, ...], target: tuple[int, ...]) -> dict[str, object]:
  image: dict[int, set[int]] = {}
  for left, right in zip(source, target):
    image.setdefault(left, set()).add(right)
  ambiguous = {key: values for key, values in image.items() if len(values) > 1}
  return {
    "is_function": not ambiguous,
    "source_labels": len(image),
    "target_labels": len(set(target)),
    "maximum_targets_per_source": max(map(len, image.values())),
    "ambiguous_source_labels": len(ambiguous),
  }


def common_partition_summary(
    left: tuple[int, ...], right: tuple[int, ...]
) -> dict[str, object]:
  """Return the maximal deterministic common partition of two labelings."""

  parent: dict[tuple[str, int], tuple[str, int]] = {}

  def find(node: tuple[str, int]) -> tuple[str, int]:
    parent.setdefault(node, node)
    while parent[node] != node:
      parent[node] = parent[parent[node]]
      node = parent[node]
    return node

  def union(first: tuple[str, int], second: tuple[str, int]) -> None:
    first_root = find(first)
    second_root = find(second)
    if first_root != second_root:
      parent[second_root] = first_root

  for first, second in zip(left, right):
    union(("l", first), ("r", second))
  sample_components: dict[tuple[str, int], list[int]] = {}
  for row, first in enumerate(left):
    root = find(("l", first))
    sample_components.setdefault(root, []).append(row)
  components = sorted(sample_components.values(), key=lambda rows: (-len(rows), rows))
  sizes = [len(rows) for rows in components]
  return {
    "components": len(sizes),
    "sample_component_sizes": sizes,
    "information_bits_upper_bound": (len(sizes) - 1).bit_length(),
    "operand_pairs_by_component": [
      [[row // 8, row % 8] for row in rows] for rows in components
    ],
  }


def semantic_features() -> tuple[tuple[str, tuple[int, ...]], ...]:
  features = []
  for bit in range(3):
    features.append((f"a{bit}", tuple((a >> bit) & 1 for a in range(8) for _b in range(8))))
  for bit in range(3):
    features.append((f"b{bit}", tuple((b >> bit) & 1 for _a in range(8) for b in range(8))))
  for bit in range(6):
    features.append((f"p{bit}", tuple(((a * b) >> bit) & 1 for a in range(8) for b in range(8))))
  return tuple(features)


def minimal_semantic_conditioners(
    source: tuple[int, ...], target: tuple[int, ...], *, limit: int = 16
) -> dict[str, object]:
  """Find smallest semantic-bit sets making target a function of source."""

  features = semantic_features()
  for size in range(len(features) + 1):
    winners = []
    for selected in combinations(range(len(features)), size):
      image: dict[tuple[int, ...], int] = {}
      valid = True
      for row, (left, right) in enumerate(zip(source, target)):
        key = (left, *(features[index][1][row] for index in selected))
        if key in image and image[key] != right:
          valid = False
          break
        image[key] = right
      if valid:
        winners.append([features[index][0] for index in selected])
        if len(winners) >= limit:
          break
    if winners:
      return {"minimum_bits": size, "feature_sets": winners}
  raise AssertionError("all operand bits must determine every valid-row label")


def truth_vector(function) -> int:
  """Pack a Boolean function of ``(a, b)`` into a 64-bit integer."""

  result = 0
  for a in range(8):
    for b in range(8):
      result |= int(bool(function(a, b))) << (8 * a + b)
  return result


def coordinate_vectors(labels: tuple[int, ...], width: int, stride: int) -> tuple[int, ...]:
  """Return MSB-first coordinate truth vectors on the low 3x3 face."""

  columns = [0] * width
  for a in range(8):
    for b in range(8):
      label = labels[stride * a + b]
      row = 8 * a + b
      for coordinate in range(width):
        columns[coordinate] |= ((label >> (width - 1 - coordinate)) & 1) << row
  return tuple(columns)


def extension_delta_vectors() -> tuple[int, ...]:
  """Return q(a,b+8) XOR q(a,b) for all seven 3x4 coordinates."""

  columns = [0] * 7
  for a in range(8):
    for b in range(8):
      low = _THREE_BY_FOUR_SEVEN_AUX_LABELS[16 * a + b]
      high = _THREE_BY_FOUR_SEVEN_AUX_LABELS[16 * a + b + 8]
      delta = low ^ high
      row = 8 * a + b
      for coordinate in range(7):
        columns[coordinate] |= ((delta >> (6 - coordinate)) & 1) << row
  return tuple(columns)


def xor_combination(columns: tuple[int, ...], selector: int) -> int:
  result = 0
  for index, column in enumerate(columns):
    if selector & (1 << index):
      result ^= column
  return result


def selector_name(selector: int, prefix: str, width: int) -> str:
  names = [f"{prefix}{index}" for index in range(width) if selector & (1 << index)]
  return " ^ ".join(names) if names else "0"


def affine_name(selector: int, prefix: str, width: int) -> str:
  """Name a selector over ``(constant, coordinate_0, ..., coordinate_n)``."""

  names = ["1"] if selector & 1 else []
  names.extend(
    f"{prefix}{index}"
    for index in range(width)
    if selector & (1 << (index + 1))
  )
  return " ^ ".join(names) if names else "0"


def linear_basis(columns: tuple[int, ...]) -> dict[int, tuple[int, int]]:
  """Return pivot -> (vector, generator selector) for a GF(2) span."""

  basis: dict[int, tuple[int, int]] = {}
  for index, original in enumerate(columns):
    vector = original
    selector = 1 << index
    while vector:
      pivot = vector.bit_length() - 1
      if pivot not in basis:
        basis[pivot] = (vector, selector)
        break
      vector ^= basis[pivot][0]
      selector ^= basis[pivot][1]
  return basis


def representation(vector: int, columns: tuple[int, ...]) -> int | None:
  basis = linear_basis(columns)
  selector = 0
  while vector:
    pivot = vector.bit_length() - 1
    if pivot not in basis:
      return None
    vector ^= basis[pivot][0]
    selector ^= basis[pivot][1]
  return selector


def anf_terms(vector: int) -> tuple[tuple[str, ...], ...]:
  """Return ANF monomials for a truth vector in LSB operand-bit order."""

  # Row index is (a2 a1 a0 b2 b1 b0) in binary.  Re-index it so subset
  # bit i corresponds to VARIABLES[i].
  values = [0] * ROW_COUNT
  for a in range(8):
    for b in range(8):
      subset = 0
      for bit in range(3):
        subset |= ((a >> bit) & 1) << bit
        subset |= ((b >> bit) & 1) << (bit + 3)
      values[subset] = (vector >> (8 * a + b)) & 1
  for bit in range(6):
    for subset in range(ROW_COUNT):
      if subset & (1 << bit):
        values[subset] ^= values[subset ^ (1 << bit)]
  return tuple(
    tuple(VARIABLES[bit] for bit in range(6) if subset & (1 << bit))
    for subset, coefficient in enumerate(values)
    if coefficient
  )


def anf_summary(vector: int) -> dict[str, object]:
  terms = anf_terms(vector)
  degree = max((len(term) for term in terms), default=0)
  rendered = ["1" if not term else "*".join(term) for term in terms]
  return {
    "degree": degree,
    "term_count": len(terms),
    "weight": vector.bit_count(),
    "anf": " ^ ".join(rendered),
  }


def main() -> None:
  q33 = coordinate_vectors(_THREE_BY_THREE_FOUR_AUX_LABELS, 4, 8)
  q34_low = coordinate_vectors(_THREE_BY_FOUR_SEVEN_AUX_LABELS, 7, 16)
  q34_delta = extension_delta_vectors()
  labels33 = {
    "direct": face_labels_33(),
    "transposed": face_labels_33(transpose=True),
  }
  labels34 = {
    "direct": face_labels_34(),
    "transposed": face_labels_34(transpose=True),
  }

  span33 = (ONE, *q33)
  stable = truth_vector(
    lambda a, b: ((b >> 1) & 1)
    and sum((((a >> 0) & 1), 1 - ((a >> 1) & 1), 1 - (b & 1))) >= 2
  )

  invariant = []
  aligned = []
  delta_classes = []
  for selector in range(1, 1 << 7):
    low = xor_combination(q34_low, selector)
    delta = xor_combination(q34_delta, selector)
    old_representation = representation(low, span33)
    if delta == 0:
      invariant.append(selector)
    if old_representation is not None:
      aligned.append(
        {
          "new": selector_name(selector, "v", 7),
          "old": affine_name(old_representation, "c", 4),
          "invariant": delta == 0,
        }
      )
    summary = anf_summary(delta)
    delta_classes.append(
      {
        "selector": selector,
        "coordinate": selector_name(selector, "v", 7),
        **summary,
      }
    )

  invariant_basis = linear_basis(
    tuple(xor_combination(q34_low, selector) for selector in invariant)
  )
  delta_rank = len(linear_basis(q34_delta))
  best_deltas = sorted(
    (item for item in delta_classes if item["weight"]),
    key=lambda item: (item["degree"], item["term_count"], item["weight"], item["selector"]),
  )[:16]

  stable33 = representation(stable, span33)
  stable34 = representation(stable, (ONE, *q34_low))
  nonlinear_alignment = {}
  for old_orientation, old_labels in labels33.items():
    for new_orientation, new_labels in labels34.items():
      name = f"old_{old_orientation}__new_{new_orientation}"
      nonlinear_alignment[name] = {
        "old_from_new": dependency_summary(new_labels, old_labels),
        "new_from_old": dependency_summary(old_labels, new_labels),
        "maximal_common_partition": common_partition_summary(old_labels, new_labels),
        "minimum_semantic_conditioning_for_old_from_new": (
          minimal_semantic_conditioners(new_labels, old_labels)
        ),
      }
  payload = {
    "format": "cryptoqubo.multiplication-codebook-recurrence-audit.v1",
    "interpretation": {
      "c0": "constant one; c1..c4 are the learned 3x3 coordinates",
      "v0_to_v6": "the learned 3x4 coordinates, MSB first",
      "warning": "GF(2) recoding exposes structure but is not itself a free QUBO substitution",
    },
    "rank": {
      "three_by_three_affine": len(linear_basis(span33)),
      "three_by_four_low_affine": len(linear_basis((ONE, *q34_low))),
      "new_column_delta": delta_rank,
      "new_column_invariant": 7 - delta_rank,
      "invariant_truth_function_rank": len(invariant_basis),
    },
    "stable_coordinate": {
      "expression": "b1 & majority(a0, ~a1, ~b0)",
      "three_by_three": (
        affine_name(stable33, "c", 4)
        if stable33 is not None else None
      ),
      "three_by_four_low": (
        affine_name(stable34, "v", 7)
        if stable34 is not None else None
      ),
      "three_by_four_delta_zero": (
        stable34 is not None
        and xor_combination(q34_delta, stable34 >> 1) == 0
      ),
    },
    "nonlinear_orientation_audit": nonlinear_alignment,
    "three_by_three_transposition": {
      "direct_from_transposed": dependency_summary(
        labels33["transposed"], labels33["direct"]
      ),
      "maximal_common_partition": common_partition_summary(
        labels33["direct"], labels33["transposed"]
      ),
      "minimum_semantic_conditioning": minimal_semantic_conditioners(
        labels33["transposed"], labels33["direct"]
      ),
    },
    "invariant_combinations": [selector_name(value, "v", 7) for value in invariant],
    "affine_alignments": aligned,
    "simplest_nonzero_new_column_deltas": best_deltas,
  }
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
