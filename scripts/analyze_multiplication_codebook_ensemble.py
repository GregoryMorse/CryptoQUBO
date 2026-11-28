#!/usr/bin/env python3
"""Compare independent exact multiplication codebooks modulo arbitrary labels."""

from __future__ import annotations

import json
from itertools import product
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.multiplication_qubo import (
  _THREE_BY_FOUR_SEVEN_AUX_LABELS,
  _THREE_BY_THREE_FOUR_AUX_LABELS,
  three_by_four_seven_aux_qubo,
  three_by_three_four_aux_qubo,
)
from compiler.atom_qubo import evaluate_qubo as evaluate_atom_qubo
from sat_qubo.multiplication_qubo import evaluate_qubo_encoding
from scripts.analyze_multiplication_codebook_recurrence import (
  common_partition_summary,
  dependency_summary,
  minimal_semantic_conditioners,
)
from scripts.search_canonical_multiplication_state import canonical_state


SERVER_CERTIFICATES = (
  ROOT / "research_results/multiplication_tiles/mul3x4_seven_drop4_server.json",
  ROOT / "research_results/multiplication_tiles/mul3x4_seven_drop5_server.json",
)


def valid_labels_from_columns(columns: list[list[int]]) -> tuple[int, ...]:
  labels = []
  for first in range(8):
    for second in range(16):
      row = int(f"{first:03b}{second:04b}{first * second:07b}", 2)
      label = 0
      for column in columns:
        label = (label << 1) | int(column[row])
      labels.append(label)
  return tuple(labels)


def load_server_labels(path: Path) -> tuple[int, ...]:
  payload = json.loads(path.read_text(encoding="utf-8"))
  if payload["status"] != "sat" or payload["auxiliary_count"] != 7:
    raise ValueError(f"{path} is not an exact seven-coordinate certificate")
  return valid_labels_from_columns(payload["auxiliary_truth_columns"])


def face(labels: tuple[int, ...], *, transpose: bool = False) -> tuple[int, ...]:
  return tuple(
    labels[16 * (second if transpose else first) + (first if transpose else second)]
    for first in range(8) for second in range(8)
  )


def common_partition_many(labelings: dict[str, tuple[int, ...]]) -> dict[str, object]:
  """Find the maximal sample partition determined by every codebook."""

  names = tuple(labelings)
  length = len(labelings[names[0]])
  if any(len(values) != length for values in labelings.values()):
    raise ValueError("labelings must cover the same samples")
  parent: dict[tuple[str, int], tuple[str, int]] = {}

  def find(node: tuple[str, int]) -> tuple[str, int]:
    parent.setdefault(node, node)
    while parent[node] != node:
      parent[node] = parent[parent[node]]
      node = parent[node]
    return node

  def union(first: tuple[str, int], second: tuple[str, int]) -> None:
    left = find(first)
    right = find(second)
    if left != right:
      parent[right] = left

  for row in range(length):
    anchor = (names[0], labelings[names[0]][row])
    for name in names[1:]:
      union(anchor, (name, labelings[name][row]))
  groups: dict[tuple[str, int], list[int]] = {}
  for row in range(length):
    root = find((names[0], labelings[names[0]][row]))
    groups.setdefault(root, []).append(row)
  components = sorted(groups.values(), key=lambda rows: (-len(rows), rows))
  return {
    "codebooks": list(names),
    "components": len(components),
    "component_sizes": [len(rows) for rows in components],
    "operand_pairs_by_component": [
      [[row // 8, row % 8] for row in rows] for rows in components
    ] if length == 64 else None,
  }


def same_partition(first: tuple[int, ...], second: tuple[int, ...]) -> bool:
  return all(
    (first[i] == first[j]) == (second[i] == second[j])
    for i in range(len(first)) for j in range(i)
  )


def zero_fiber_state_summary(
    coefficients,
    second_width: int,
    auxiliary_count: int,
    *,
    atom_order: bool,
) -> dict[str, object]:
  multiplicities: dict[int, int] = {}
  label_states: dict[int, set[tuple[int, int]]] = {}
  semantic_count = 2 * (3 + second_width)
  for first in range(8):
    for second in range(1 << second_width):
      row = int(
        f"{first:03b}{second:0{second_width}b}"
        f"{first * second:0{3 + second_width}b}",
        2,
      )
      original = tuple((row >> shift) & 1 for shift in reversed(range(semantic_count)))
      zero_labels = []
      for auxiliary in product((0, 1), repeat=auxiliary_count):
        energy = (
          evaluate_atom_qubo(coefficients, original + auxiliary)
          if atom_order else
          evaluate_qubo_encoding(coefficients, original, auxiliary)
        )
        if energy == 0:
          zero_labels.append(sum(
            bit << (auxiliary_count - 1 - index)
            for index, bit in enumerate(auxiliary)
          ))
      multiplicities[len(zero_labels)] = multiplicities.get(len(zero_labels), 0) + 1
      for label in zero_labels:
        label_states.setdefault(label, set()).add(
          canonical_state(first, second & 7)
        )
  ambiguous = {
    label: sorted(states) for label, states in label_states.items()
    if len(states) > 1
  }
  return {
    "zero_labels_per_semantic_row": multiplicities,
    "distinct_zero_labels": len(label_states),
    "canonical_state_is_intrinsic": not ambiguous,
    "ambiguous_labels": ambiguous,
  }


def main() -> None:
  full = {"checked": tuple(_THREE_BY_FOUR_SEVEN_AUX_LABELS)}
  for path in SERVER_CERTIFICATES:
    if path.exists():
      full[path.stem] = load_server_labels(path)
  direct = {name: face(labels) for name, labels in full.items()}
  transposed = {name: face(labels, transpose=True) for name, labels in full.items()}
  old_direct = tuple(_THREE_BY_THREE_FOUR_AUX_LABELS)
  old_transposed = tuple(
    _THREE_BY_THREE_FOUR_AUX_LABELS[8 * second + first]
    for first in range(8) for second in range(8)
  )

  pairwise = {}
  names = tuple(full)
  for first_index, first_name in enumerate(names):
    for second_name in names[first_index + 1:]:
      pairwise[f"{first_name}__{second_name}"] = {
        "same_full_codebook": full[first_name] == full[second_name],
        "full_common_partition": common_partition_summary(
          full[first_name], full[second_name]
        ),
        "face_common_partition": common_partition_summary(
          direct[first_name], direct[second_name]
        ),
      }

  old_comparisons = {}
  for name in names:
    for old_orientation, old in (
        ("direct", old_direct), ("transposed", old_transposed)
    ):
      for new_orientation, new in (
          ("direct", direct[name]), ("transposed", transposed[name])
      ):
        key = f"{name}__old_{old_orientation}__new_{new_orientation}"
        old_comparisons[key] = {
          "old_from_new": dependency_summary(new, old),
          "common_partition": common_partition_summary(old, new),
          "minimum_semantic_conditioning": minimal_semantic_conditioners(new, old),
        }

  robust_direct = common_partition_many({"old": old_direct, **direct})
  stable = tuple(
    int(
      ((second >> 1) & 1)
      and sum(((first & 1), 1 - ((first >> 1) & 1), 1 - (second & 1))) >= 2
    )
    for first in range(8) for second in range(8)
  )
  puncture = tuple(
    int(first == 5 and second == 3)
    for first in range(8) for second in range(8)
  )
  proposed_state = tuple(2 * threshold + rare for threshold, rare in zip(stable, puncture))
  robust_labels = [0] * 64
  for label, rows in enumerate(robust_direct["operand_pairs_by_component"]):
    for first, second in rows:
      robust_labels[8 * first + second] = label

  payload = {
    "format": "cryptoqubo.multiplication-codebook-ensemble-audit.v1",
    "certificate_names": list(names),
    "pairwise_independent_certificates": pairwise,
    "old_new_orientation_comparisons": old_comparisons,
    "robust_direct_partition": robust_direct,
    "recognized_robust_state": {
      "matches": same_partition(tuple(robust_labels), proposed_state),
      "threshold": "b1 & majority(a0, not a1, not b0)",
      "puncture": "(a == 5) & (b == 3)",
      "puncture_anf": "a0*a2*(1-a1)*b0*b1*(1-b2)",
      "interpretation": "ordinary threshold/carry state plus one sparse exceptional configuration",
    },
    "zero_fiber_audit": {
      "3x3_q4_checked": zero_fiber_state_summary(
        three_by_three_four_aux_qubo().coefficients, 3, 4, atom_order=False
      ),
      "3x4_q7_checked": zero_fiber_state_summary(
        three_by_four_seven_aux_qubo().coefficients, 4, 7, atom_order=False
      ),
      **{
        path.stem: zero_fiber_state_summary(
          json.loads(path.read_text(encoding="utf-8"))["encoding"]["coefficients"],
          4,
          7,
          atom_order=True,
        )
        for path in SERVER_CERTIFICATES if path.exists()
      },
    },
    "robust_all_orientation_partition": common_partition_many({
      "old_direct": old_direct,
      "old_transposed": old_transposed,
      **{f"{name}_direct": values for name, values in direct.items()},
      **{f"{name}_transposed": values for name, values in transposed.items()},
    }),
  }
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
