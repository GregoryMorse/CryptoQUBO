#!/usr/bin/env python3
"""Describe learned r=10 residual coordinates as six-input Boolean maps."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.run_residual_composite_seed_portfolio import _columns  # noqa: E402
from scripts.search_residual_latent_codebook import _instance  # noqa: E402


def _anf_masks(truth_code: int, width: int) -> tuple[int, ...]:
  values = [(truth_code >> word) & 1 for word in range(1 << width)]
  for bit in range(width):
    coordinate = 1 << bit
    for mask in range(1 << width):
      if mask & coordinate:
        values[mask] ^= values[mask ^ coordinate]
  return tuple(mask for mask, value in enumerate(values) if value)


def _rank(columns) -> int:
  basis = {}
  for value in columns:
    value = int(value)
    while value:
      pivot = value.bit_length() - 1
      if pivot not in basis:
        basis[pivot] = value
        break
      value ^= basis[pivot]
  return len(basis)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("target", type=Path)
  parser.add_argument("catalog", type=Path)
  parser.add_argument("--auxiliary-count", default="3")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  residual, _predicate, _known = _instance(args.target)
  catalog = json.loads(args.catalog.read_text(encoding="utf-8"))
  record = catalog["best_by_auxiliary_count"][str(args.auxiliary_count)]
  masks = tuple(map(int, record["auxiliary_truth_masks"]))

  truth_codes = []
  labels = []
  for word in range(64):
    x = tuple((word >> index) & 1 for index in range(6))
    e = (residual >> word) & 1
    row = sum(bit << (6 - index) for index, bit in enumerate((*x, e)))
    label = sum(((mask >> row) & 1) << index for index, mask in enumerate(masks))
    labels.append(label)
  for coordinate in range(len(masks)):
    truth_codes.append(sum(
      ((labels[word] >> coordinate) & 1) << word for word in range(64)
    ))

  known = _columns()
  known_columns = tuple(map(int, known.values()))
  coordinate_records = []
  for truth in truth_codes:
    anf = _anf_masks(truth, 6)
    nearest = min(
      (
        min((truth ^ value).bit_count(), ((truth ^ value) ^ ((1 << 64) - 1)).bit_count()),
        name,
      )
      for name, value in known.items()
    )
    coordinate_records.append({
      "truth_code": truth,
      "weight": truth.bit_count(),
      "anf_degree": max((mask.bit_count() for mask in anf), default=0),
      "anf_term_count": len(anf),
      "anf_masks": list(anf),
      "nearest_named_state": nearest[1],
      "nearest_named_state_distance_up_to_complement": nearest[0],
    })

  transitions = {}
  for bit in range(6):
    by_label = {
      label: sorted({
        labels[word ^ (1 << bit)]
        for word in range(64) if labels[word] == label
      })
      for label in sorted(set(labels))
    }
    transitions[f"x{bit}"] = {
      "deterministic": all(len(values) == 1 for values in by_label.values()),
      "maximum_branching": max(map(len, by_label.values())),
      "images": {str(label): values for label, values in by_label.items()},
    }

  result = {
    "format": "cryptoqubo.dyadic-residual-codebook-analysis.v1",
    "auxiliary_count": len(masks),
    "distinct_labels": len(set(labels)),
    "label_histogram": dict(sorted(Counter(labels).items())),
    "global_input_complement_label_xors": sorted({
      labels[word] ^ labels[word ^ 63] for word in range(64)
    }),
    "coordinate_records": coordinate_records,
    "single_input_flip_state_transitions": transitions,
    "named_state_rank": _rank(((1 << 64) - 1, *known_columns)),
    "rank_after_learned_coordinates": _rank(
      ((1 << 64) - 1, *known_columns, *truth_codes)
    ),
    "learned_affine_rank": _rank(((1 << 64) - 1, *truth_codes)),
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(args.output.suffix + ".tmp")
    temporary.write_text(rendered, encoding="utf-8")
    temporary.replace(args.output)
  print(rendered, end="")


if __name__ == "__main__":
  main()
