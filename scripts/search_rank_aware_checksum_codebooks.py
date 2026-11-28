#!/usr/bin/env python3
"""Resample checksum witnesses while minimizing quadratic feature rank.

Checksum coverage normally chooses the first DP witness for every semantic
fiber.  That arbitrary tie-breaking can destroy all useful quadratic
structure.  For the small operand widths used by modular leaves, all operand
words can instead be grouped by ``(residue, checksum)`` once.  We then sample
complete codebooks cheaply and retain those with the lowest exact GF(2)
quadratic-feature rank.  Low GF(2) rank is a filter, not a real-separability
proof; survivors must pass the residual-margin and exact-oracle stages.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from analyze_quadratic_zero_rank import (
  checksum_quotient_rows,
  gf2_row_rank,
  quadratic_feature_bits,
)
from search_affine_checksum_codebook import modular_product_semantics
from certify_checksum_quadratic_no_go import feature_matrix


def grouped_operand_words(basis, coefficients, modulus: int, q: int):
  width = len(basis)
  word_ids = np.arange(1 << width, dtype=np.uint32)
  bits = ((word_ids[:, None] >> np.arange(width)) & 1).astype(np.int16)
  residues = (bits @ np.asarray(basis, dtype=np.int64)) % modulus
  checksums = (bits @ np.asarray(coefficients, dtype=np.int64)) % q
  groups = [[[] for _ in range(q)] for _ in range(modulus)]
  for word, residue, checksum in zip(word_ids, residues, checksums):
    groups[int(residue)][int(checksum)].append(int(word))
  return groups


def word_bits(word: int, width: int):
  return tuple((word >> bit) & 1 for bit in range(width))


def sample_codebook(payload, left_groups, right_groups, rng):
  modulus = int(payload["modulus"])
  target = int(payload["target"])
  q = int(payload["checksum"]["prime"])
  constant = int(payload["checksum"].get("constant", 0)) % q
  left_width = len(payload["left_basis"])
  right_width = len(payload["right_basis"])
  witnesses = []
  for semantic in modular_product_semantics(modulus, target):
    left_residue, right_residue = semantic
    choices = []
    weights = []
    for left_checksum in range(q):
      right_checksum = (constant - left_checksum) % q
      left_words = left_groups[left_residue][left_checksum]
      right_words = right_groups[right_residue][right_checksum]
      weight = len(left_words) * len(right_words)
      if weight:
        choices.append((left_words, right_words))
        weights.append(weight)
    if not choices:
      raise RuntimeError(f"lost covered semantic fiber {semantic}")
    choice = choices[int(rng.choice(len(choices), p=np.asarray(weights) / sum(weights)))]
    left_word = choice[0][int(rng.integers(len(choice[0])))]
    right_word = choice[1][int(rng.integers(len(choice[1])))]
    row = word_bits(left_word, left_width) + word_bits(right_word, right_width)
    witnesses.append({
      "semantic": list(semantic),
      "original": list(row),
      "auxiliary": [],
    })
  return witnesses


def combined_candidates(payload, left_groups, right_groups, semantic):
  """Yield every checksum-compatible representative of one semantic fiber."""
  q = int(payload["checksum"]["prime"])
  constant = int(payload["checksum"].get("constant", 0)) % q
  left_width = len(payload["left_basis"])
  right_width = len(payload["right_basis"])
  left_residue, right_residue = semantic
  for left_checksum in range(q):
    right_checksum = (constant - left_checksum) % q
    for left_word in left_groups[left_residue][left_checksum]:
      left_bits = word_bits(left_word, left_width)
      for right_word in right_groups[right_residue][right_checksum]:
        yield left_bits + word_bits(right_word, right_width)


def reduce_gf2(value: int, basis: dict[int, int]):
  while value:
    pivot = value.bit_length() - 1
    previous = basis.get(pivot)
    if previous is None:
      break
    value ^= previous
  return value


def add_gf2(value: int, basis: dict[int, int]):
  value = reduce_gf2(value, basis)
  if value:
    basis[value.bit_length() - 1] = value
    return True
  return False


def greedy_rank_codebook(
    payload, left_groups, right_groups, rng, quotient_width: int,
    avoid_features=(),
):
  """Choose each fiber witness to grow GF(2) rank as slowly as possible."""
  semantics = list(modular_product_semantics(
    int(payload["modulus"]), int(payload["target"])
  ))
  rng.shuffle(semantics)
  coefficients = tuple(map(int, payload["checksum"]["coefficients"]))
  constant = int(payload["checksum"].get("constant", 0))
  q = int(payload["checksum"]["prime"])
  basis = {}
  selected = {}
  for semantic in semantics:
    candidates = []
    for row in combined_candidates(payload, left_groups, right_groups, semantic):
      total = sum(coefficient * bit for coefficient, bit in zip(coefficients, row))
      quotient, remainder = divmod(total - constant, q)
      if remainder or not 0 <= quotient < (1 << quotient_width):
        continue
      augmented = row + tuple(
        (quotient >> bit) & 1 for bit in range(quotient_width)
      )
      feature = quadratic_feature_bits(augmented)
      reduced = reduce_gf2(feature, basis)
      candidates.append((reduced, feature, row))
    if not candidates:
      raise RuntimeError(f"no quotient-encodable representative for {semantic}")
    if avoid_features:
      avoided_remainders = {
        reduce_gf2(feature, basis) for feature in avoid_features
      }
      avoided_remainders.discard(0)
      safe = [
        candidate for candidate in candidates
        if candidate[0] == 0 or candidate[0] not in avoided_remainders
      ]
      if safe:
        candidates = safe
    dependent = [candidate for candidate in candidates if candidate[0] == 0]
    if dependent:
      chosen = dependent[int(rng.integers(len(dependent)))]
    else:
      best_weight = min(candidate[0].bit_count() for candidate in candidates)
      best = [
        candidate for candidate in candidates
        if candidate[0].bit_count() == best_weight
      ]
      chosen = best[int(rng.integers(len(best)))]
    add_gf2(chosen[1], basis)
    selected[semantic] = {
      "semantic": list(semantic),
      "original": list(chosen[2]),
      "auxiliary": [],
    }
  return [selected[semantic] for semantic in sorted(selected)]


def augmented_gf2_rank(payload, witnesses):
  rows = [tuple(map(int, witness["original"])) for witness in witnesses]
  augmented, metadata = checksum_quotient_rows(payload, rows)
  variable_count = len(augmented[0])
  feature_count = 1 + variable_count + variable_count * (variable_count - 1) // 2
  rank, _basis, _sources = gf2_row_rank(
    (quadratic_feature_bits(row) for row in augmented), feature_count
  )
  return rank, feature_count, metadata


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificate", type=Path)
  parser.add_argument("--samples", type=int, default=100)
  parser.add_argument("--seed", type=int, default=409321)
  parser.add_argument(
    "--selection",
    choices=("random", "greedy-rank"),
    default="greedy-rank",
  )
  parser.add_argument(
    "--numeric-collision-screen",
    action="store_true",
    help="rank selected and avoided rows numerically over the reals",
  )
  parser.add_argument(
    "--avoid-probe",
    type=Path,
    action="append",
    help="prefer codebooks whose GF(2) span excludes this probe collision row",
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  payload = json.loads(args.certificate.read_text(encoding="utf-8"))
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
  rng = np.random.default_rng(args.seed)
  source_rows = [
    tuple(map(int, witness["original"])) for witness in payload["zero_witnesses"]
  ]
  _source_augmented, source_metadata = checksum_quotient_rows(payload, source_rows)
  quotient_width = int(source_metadata["checksum_quotient_width"])
  avoid_rows = []
  avoid_features = []
  for probe_path in args.avoid_probe or ():
    probe = json.loads(probe_path.read_text(encoding="utf-8"))
    avoid_row = tuple(map(int, probe["first_sampled_collision_row"]))
    expected_width = int(payload["original_bits"]) + quotient_width
    if len(avoid_row) != expected_width:
      raise ValueError("avoid-probe collision width does not match codebook")
    avoid_rows.append(avoid_row)
    avoid_features.append(quadratic_feature_bits(avoid_row))
  best = None
  ranks = []
  for sample in range(args.samples):
    if args.selection == "greedy-rank":
      witnesses = greedy_rank_codebook(
        payload, left_groups, right_groups, rng, quotient_width, avoid_features
      )
    else:
      witnesses = sample_codebook(payload, left_groups, right_groups, rng)
    rank, feature_count, metadata = augmented_gf2_rank(payload, witnesses)
    ranks.append(rank)
    escaped_collisions = None
    if avoid_features:
      rows = [tuple(map(int, witness["original"])) for witness in witnesses]
      augmented, _metadata = checksum_quotient_rows(payload, rows)
      _rank, span_basis, _sources = gf2_row_rank(
        (quadratic_feature_bits(row) for row in augmented), feature_count
      )
      escaped_collisions = sum(
        reduce_gf2(feature, span_basis) != 0 for feature in avoid_features
      )
    numeric_rank = None
    numeric_escaped = None
    if args.numeric_collision_screen and avoid_rows:
      rows = [tuple(map(int, witness["original"])) for witness in witnesses]
      augmented, _metadata = checksum_quotient_rows(payload, rows)
      matrix = feature_matrix(augmented).astype(float)
      numeric_rank = int(np.linalg.matrix_rank(matrix, tol=1e-9))
      numeric_escaped = 0
      for avoid_row in avoid_rows:
        augmented_rank = int(np.linalg.matrix_rank(
          np.vstack((matrix, feature_matrix([avoid_row]).astype(float))),
          tol=1e-9,
        ))
        numeric_escaped += augmented_rank > numeric_rank
    score = (
      numeric_escaped if numeric_escaped is not None else -1,
      escaped_collisions or 0,
      -rank,
    )
    if best is None or score > best[0]:
      best = (score, rank, sample, witnesses, feature_count, metadata)

  _score, rank, sample, witnesses, feature_count, metadata = best
  result = dict(payload)
  result["format"] = "cryptoqubo.rank-aware-affine-checksum-codebook.v1"
  result["zero_witnesses"] = witnesses
  result["rank_aware_resampling"] = {
    "source": str(args.certificate),
    "seed": args.seed,
    "samples": args.samples,
    "selection": args.selection,
    "best_sample": sample,
    "rank_field": "GF(2)",
    "best_augmented_quadratic_rank": rank,
    "augmented_quadratic_feature_count": feature_count,
    "minimum_rank": min(ranks),
    "median_rank": float(np.median(ranks)),
    "maximum_rank": max(ranks),
    "avoid_probes": [str(path) for path in args.avoid_probe or ()],
    "avoided_collision_rows": [list(row) for row in avoid_rows],
    "numeric_collision_screen": args.numeric_collision_screen,
    "best_collisions_escaped_numeric_real_span": (
      int(_score[0]) if args.numeric_collision_screen and avoid_rows else None
    ),
    "best_collisions_escaped_gf2_span": (
      int(_score[1]) if avoid_rows else None
    ),
    **metadata,
    "proof_scope": (
      "Exact GF(2) feature rank is only a structural filter. It neither "
      "proves the same rank over the reals nor proves a positive QUBO gap."
    ),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(result["rank_aware_resampling"], indent=2))


if __name__ == "__main__":
  main()
