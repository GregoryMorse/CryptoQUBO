#!/usr/bin/env python3
"""Greedily keep invalid collision vectors outside the selected real row span."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from analyze_quadratic_zero_rank import checksum_quotient_rows
from certify_checksum_quadratic_no_go import feature_matrix
from search_affine_checksum_codebook import modular_product_semantics
from search_rank_aware_checksum_codebooks import (
  combined_candidates,
  grouped_operand_words,
)
from solve_checksum_margin_master import augment_candidate


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificate", type=Path)
  parser.add_argument("--probe", type=Path, action="append", required=True)
  parser.add_argument("--samples", type=int, default=10)
  parser.add_argument("--seed", type=int, default=52601)
  parser.add_argument("--tolerance", type=float, default=1e-9)
  parser.add_argument("--collision-residual-floor", type=float, default=1e-4)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  payload = json.loads(args.certificate.read_text(encoding="utf-8"))
  source_rows = [
    tuple(map(int, witness["original"])) for witness in payload["zero_witnesses"]
  ]
  _rows, metadata = checksum_quotient_rows(payload, source_rows)
  quotient_width = int(metadata["checksum_quotient_width"])

  collision_rows = []
  for path in args.probe:
    probe = json.loads(path.read_text(encoding="utf-8"))
    collision_rows.append(tuple(map(int, probe["first_sampled_collision_row"])))
  collision_features = feature_matrix(collision_rows).astype(float)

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
  semantics = list(modular_product_semantics(
    int(payload["modulus"]), int(payload["target"])
  ))
  rng = np.random.default_rng(args.seed)
  best = None

  for sample in range(args.samples):
    order = list(semantics)
    rng.shuffle(order)
    basis = np.empty((collision_features.shape[1], 0), dtype=float)
    collision_residuals = collision_features.copy()
    selected = {}
    unavoidable = 0
    for semantic in order:
      candidates = []
      originals = []
      for original in combined_candidates(
          payload, left_groups, right_groups, semantic
      ):
        augmented = augment_candidate(payload, original, quotient_width)
        if augmented is None:
          continue
        candidates.append(augmented)
        originals.append(tuple(original))
      matrix = feature_matrix(candidates).astype(float)
      residuals = matrix.copy()
      if basis.shape[1]:
        residuals -= (residuals @ basis) @ basis.T
        # One reorthogonalization pass controls accumulated QR drift.
        residuals -= (residuals @ basis) @ basis.T
      norms = np.linalg.norm(residuals, axis=1)
      dependent = np.flatnonzero(norms <= args.tolerance)
      if len(dependent):
        choice = int(dependent[int(rng.integers(len(dependent)))])
      else:
        units = residuals / norms[:, None]
        projections = units @ collision_residuals.T
        current_sq = np.sum(collision_residuals ** 2, axis=1)
        remaining_sq = current_sq[None, :] - projections ** 2
        scores = np.min(remaining_sq, axis=1)
        safe = np.flatnonzero(np.all(
          remaining_sq > args.collision_residual_floor ** 2, axis=1
        ))
        if len(safe):
          best_score = np.max(scores[safe])
          choices = safe[np.isclose(scores[safe], best_score)]
          choice = int(choices[int(rng.integers(len(choices)))])
        else:
          unavoidable += 1
          choice = int(np.argmax(scores))
        unit = units[choice]
        # Reorthogonalize the selected direction before updating the basis.
        if basis.shape[1]:
          unit -= basis @ (basis.T @ unit)
          unit /= np.linalg.norm(unit)
        basis = np.column_stack((basis, unit))
        collision_residuals -= (
          collision_residuals @ unit
        )[:, None] * unit[None, :]
      selected[semantic] = {
        "semantic": list(semantic),
        "original": list(originals[choice]),
        "auxiliary": [],
      }

    witnesses = [selected[semantic] for semantic in sorted(selected)]
    original_rows = [tuple(witness["original"]) for witness in witnesses]
    augmented_rows, _metadata = checksum_quotient_rows(payload, original_rows)
    selected_matrix = feature_matrix(augmented_rows).astype(float)
    rank = int(np.linalg.matrix_rank(selected_matrix, tol=args.tolerance))
    escaped = []
    for collision in collision_rows:
      augmented_rank = int(np.linalg.matrix_rank(
        np.vstack((selected_matrix, feature_matrix([collision]).astype(float))),
        tol=args.tolerance,
      ))
      escaped.append(augmented_rank > rank)
    score = (sum(escaped), -unavoidable, -rank)
    if best is None or score > best[0]:
      best = (score, sample, witnesses, rank, escaped, unavoidable)

  score, sample, witnesses, rank, escaped, unavoidable = best
  result = dict(payload)
  result["format"] = "cryptoqubo.real-collision-aware-checksum-codebook.v1"
  result["zero_witnesses"] = witnesses
  result["real_collision_aware_search"] = {
    "source": str(args.certificate),
    "probes": [str(path) for path in args.probe],
    "seed": args.seed,
    "samples": args.samples,
    "best_sample": sample,
    "numerical_rank": rank,
    "collisions_escaped_numerically": escaped,
    "unavoidable_greedy_steps": unavoidable,
    "collision_residual_floor": args.collision_residual_floor,
    "proof_scope": (
      "Floating-point incremental real-span construction. Every collision "
      "escape requires exact rational-rank verification."
    ),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(result["real_collision_aware_search"], indent=2))


if __name__ == "__main__":
  main()
