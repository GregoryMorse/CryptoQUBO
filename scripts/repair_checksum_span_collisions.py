#!/usr/bin/env python3
"""Repair checksum codebooks by targeted real-span witness substitutions."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from analyze_quadratic_zero_rank import checksum_quotient_rows
from certify_checksum_quadratic_no_go import feature_matrix
from search_rank_aware_checksum_codebooks import (
  combined_candidates,
  grouped_operand_words,
)


def augmented_row(payload, row, quotient_width: int):
  coefficients = tuple(map(int, payload["checksum"]["coefficients"]))
  constant = int(payload["checksum"].get("constant", 0))
  q = int(payload["checksum"]["prime"])
  total = sum(coefficient * bit for coefficient, bit in zip(coefficients, row))
  quotient, remainder = divmod(total - constant, q)
  if remainder or not 0 <= quotient < (1 << quotient_width):
    return None
  return tuple(row) + tuple(
    (quotient >> bit) & 1 for bit in range(quotient_width)
  )


def numeric_escape_count(matrix, collisions, tolerance: float):
  rank = int(np.linalg.matrix_rank(matrix, tol=tolerance))
  escaped = []
  for collision in collisions:
    augmented_rank = int(np.linalg.matrix_rank(
      np.vstack((matrix, feature_matrix([collision]).astype(float))),
      tol=tolerance,
    ))
    escaped.append(augmented_rank > rank)
  return rank, escaped


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificate", type=Path)
  parser.add_argument("--probe", type=Path, action="append", required=True)
  parser.add_argument("--top-fibers", type=int, default=6)
  parser.add_argument("--rank-tolerance", type=float, default=1e-9)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  payload = json.loads(args.certificate.read_text(encoding="utf-8"))
  witnesses = list(payload["zero_witnesses"])
  original_rows = [tuple(map(int, witness["original"])) for witness in witnesses]
  selected_rows, metadata = checksum_quotient_rows(payload, original_rows)
  quotient_width = int(metadata["checksum_quotient_width"])
  collisions = []
  for path in args.probe:
    probe = json.loads(path.read_text(encoding="utf-8"))
    collisions.append(tuple(map(int, probe["first_sampled_collision_row"])))

  checksum = payload["checksum"]
  coefficients = tuple(map(int, checksum["coefficients"]))
  left_width = len(payload["left_basis"])
  q = int(checksum["prime"])
  left_groups = grouped_operand_words(
    payload["left_basis"], coefficients[:left_width],
    int(payload["modulus"]), q,
  )
  right_groups = grouped_operand_words(
    payload["right_basis"], coefficients[left_width:],
    int(payload["modulus"]), q,
  )

  matrix = feature_matrix(selected_rows).astype(float)
  initial_rank, initial_escaped = numeric_escape_count(
    matrix, collisions, args.rank_tolerance
  )
  contained = [index for index, escaped in enumerate(initial_escaped) if not escaped]
  influence = np.zeros(len(witnesses), dtype=float)
  for collision_index in contained:
    target = feature_matrix([collisions[collision_index]])[0].astype(float)
    coefficients_in_span, *_ = np.linalg.lstsq(matrix.T, target, rcond=1e-10)
    influence = np.maximum(influence, np.abs(coefficients_in_span))
  candidate_fibers = np.argsort(-influence)[:args.top_fibers]

  best = None
  evaluated = 0
  for fiber_index in candidate_fibers:
    semantic = tuple(map(int, witnesses[int(fiber_index)]["semantic"]))
    current = original_rows[int(fiber_index)]
    for candidate in combined_candidates(
        payload, left_groups, right_groups, semantic
    ):
      candidate = tuple(candidate)
      if candidate == current:
        continue
      augmented = augmented_row(payload, candidate, quotient_width)
      if augmented is None:
        continue
      trial_rows = list(selected_rows)
      trial_rows[int(fiber_index)] = augmented
      trial_matrix = feature_matrix(trial_rows).astype(float)
      rank, escaped = numeric_escape_count(
        trial_matrix, collisions, args.rank_tolerance
      )
      score = (sum(escaped), -rank)
      evaluated += 1
      if best is None or score > best[0]:
        best = (score, int(fiber_index), candidate, rank, escaped)

  if best is None:
    raise RuntimeError("no alternative representative was evaluated")
  score, fiber_index, candidate, rank, escaped = best
  repaired = list(witnesses)
  repaired[fiber_index] = {
    "semantic": witnesses[fiber_index]["semantic"],
    "original": list(candidate),
    "auxiliary": [],
  }
  result = dict(payload)
  result["format"] = "cryptoqubo.collision-repaired-checksum-codebook.v1"
  result["zero_witnesses"] = repaired
  result["span_collision_repair"] = {
    "source": str(args.certificate),
    "probes": [str(path) for path in args.probe],
    "initial_numerical_rank": initial_rank,
    "initial_collisions_escaped": initial_escaped,
    "candidate_fibers": [int(index) for index in candidate_fibers],
    "evaluated_substitutions": evaluated,
    "replaced_fiber_index": fiber_index,
    "replaced_semantic": witnesses[fiber_index]["semantic"],
    "final_numerical_rank": rank,
    "final_collisions_escaped": escaped,
    "proof_scope": (
      "Numerical real-rank repair only. Every escaped collision must be "
      "checked by exact rational rank before it is considered removed."
    ),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(result["span_collision_repair"], indent=2))


if __name__ == "__main__":
  main()
