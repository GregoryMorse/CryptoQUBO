#!/usr/bin/env python3
"""Search vector-output cell compositions against the exact r=10 residual."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.relation_cell_catalog import unbounded_vector_relation_cells  # noqa: E402
from scripts.run_residual_composite_seed_portfolio import _columns, FULL  # noqa: E402
from scripts.search_dyadic_quotient_module_cells import (  # noqa: E402
  _functional_quotient, scalar_truth_code,
)
from scripts.search_joint_dyadic_vector_cell import (  # noqa: E402
  exact_cell_separator, verify_cell,
)


def _gf2_rank(columns: list[int]) -> int:
  pivots: dict[int, int] = {}
  for column in columns:
    value = column
    while value:
      pivot = value.bit_length() - 1
      incumbent = pivots.get(pivot)
      if incumbent is None:
        pivots[pivot] = value
        break
      value ^= incumbent
  return len(pivots)


def _gf3_add(
    left: tuple[int, int], right: tuple[int, int],
) -> tuple[int, int]:
  """Add two packed 64-entry vectors over GF(3)."""
  left_one, left_two = left
  right_one, right_two = right
  left_zero = FULL ^ (left_one | left_two)
  right_zero = FULL ^ (right_one | right_two)
  return (
    (left_zero & right_one) | (left_one & right_zero) | (left_two & right_two),
    (left_zero & right_two) | (left_two & right_zero) | (left_one & right_one),
  )


def _gf3_basis(columns: list[int]) -> list[tuple[int, int] | None]:
  basis: list[tuple[int, int] | None] = [None] * 64
  for column in columns:
    vector = (column, 0)
    while vector[0] | vector[1]:
      pivot = (vector[0] | vector[1]).bit_length() - 1
      incumbent = basis[pivot]
      if incumbent is None:
        if (vector[1] >> pivot) & 1:
          vector = (vector[1], vector[0])
        basis[pivot] = vector
        break
      if (vector[0] >> pivot) & 1:
        vector = _gf3_add(vector, (incumbent[1], incumbent[0]))
      else:
        vector = _gf3_add(vector, incumbent)
  return basis


def _gf3_extended_rank(
    fixed_basis: list[tuple[int, int] | None], columns: list[int],
) -> int:
  basis = fixed_basis.copy()
  for column in columns:
    vector = (column, 0)
    while vector[0] | vector[1]:
      pivot = (vector[0] | vector[1]).bit_length() - 1
      incumbent = basis[pivot]
      if incumbent is None:
        if (vector[1] >> pivot) & 1:
          vector = (vector[1], vector[0])
        basis[pivot] = vector
        break
      if (vector[0] >> pivot) & 1:
        vector = _gf3_add(vector, (incumbent[1], incumbent[0]))
      else:
        vector = _gf3_add(vector, incumbent)
  return sum(value is not None for value in basis)


def _gfp_add(left: tuple[int, ...], right: tuple[int, ...],
             prime: int) -> tuple[int, ...]:
  """Add two packed 64-entry vectors over a small prime field."""
  left_values = (FULL ^ _or_masks(left), *left)
  right_values = (FULL ^ _or_masks(right), *right)
  result = [0] * (prime - 1)
  for left_value, left_mask in enumerate(left_values):
    for right_value, right_mask in enumerate(right_values):
      value = (left_value + right_value) % prime
      if value:
        result[value - 1] |= left_mask & right_mask
  return tuple(result)


def _or_masks(vector: tuple[int, ...]) -> int:
  result = 0
  for mask in vector:
    result |= mask
  return result


def _gfp_scale(vector: tuple[int, ...], scalar: int,
               prime: int) -> tuple[int, ...]:
  result = [0] * (prime - 1)
  for value, mask in enumerate(vector, 1):
    result[(value * scalar) % prime - 1] = mask
  return tuple(result)


def _gfp_basis(columns: list[int], prime: int) -> list[tuple[int, ...] | None]:
  basis: list[tuple[int, ...] | None] = [None] * 64
  for column in columns:
    vector = (column, *(0 for _ in range(prime - 2)))
    _gfp_insert(basis, vector, prime)
  return basis


def _gfp_insert(basis: list[tuple[int, ...] | None],
                vector: tuple[int, ...], prime: int) -> None:
  while _or_masks(vector):
    pivot = _or_masks(vector).bit_length() - 1
    coefficient = next(
      value for value, mask in enumerate(vector, 1) if (mask >> pivot) & 1)
    incumbent = basis[pivot]
    if incumbent is None:
      basis[pivot] = _gfp_scale(vector, pow(coefficient, -1, prime), prime)
      return
    vector = _gfp_add(
      vector, _gfp_scale(incumbent, (-coefficient) % prime, prime), prime)


def _gfp_extended_rank(fixed_basis: list[tuple[int, ...] | None],
                       columns: list[int], prime: int) -> int:
  basis = fixed_basis.copy()
  for column in columns:
    _gfp_insert(basis, (column, *(0 for _ in range(prime - 2))), prime)
  return sum(value is not None for value in basis)


def _truth_column(inputs: tuple[int, int, int], code: int) -> int:
  result = 0
  for word in range(64):
    pattern = sum(((column >> word) & 1) << bit
                  for bit, column in enumerate(inputs))
    result |= ((code >> pattern) & 1) << word
  return result


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("target", type=Path)
  parser.add_argument("--minimum-gf2-rank", type=int, default=0)
  parser.add_argument("--maximum-gf2-rank", type=int, default=32)
  parser.add_argument("--sound-gf3-filter", action="store_true")
  parser.add_argument("--sound-gf5-filter", action="store_true")
  parser.add_argument("--rank-only", action="store_true")
  parser.add_argument("--candidate-manifest-limit", type=int, default=0)
  parser.add_argument("--candidate-manifest-per-rank", type=int, default=0)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shard_count:
    parser.error("--shard-index must be in [0, --shard-count)")

  source = json.loads(args.target.read_text(encoding="utf-8"))
  gauge = source["first_support_gauge_truth_candidates"][0]
  residual = int(gauge["truth_code"])
  inputs = tuple(
    sum(((word >> bit) & 1) << word for word in range(64))
    for bit in range(6)
  )
  fixed = [
    FULL, *inputs, residual,
    *(inputs[left] & inputs[right]
      for left in range(6) for right in range(left + 1, 6)),
    *(column & residual for column in inputs),
  ]

  cells = _functional_quotient(unbounded_vector_relation_cells())
  scalar = tuple((
    scalar_truth_code(cell.code, 0),
    scalar_truth_code(cell.code, 1), cell.code,
  ) for cell in cells)
  states = _columns()
  pairs: dict[tuple[int, int], dict] = {}
  started = time.monotonic()
  for names in itertools.combinations(tuple(states), 3):
    selected = tuple(states[name] for name in names)
    cache = tuple(_truth_column(selected, code) for code in range(256))
    for first_code, second_code, cell_code in scalar:
      first = min(cache[first_code], cache[first_code] ^ FULL)
      second = min(cache[second_code], cache[second_code] ^ FULL)
      key = tuple(sorted((first, second)))
      pairs.setdefault(key, {
        "input_state_names": list(names), "cell_code": cell_code,
        "output_truth_codes": list(key),
      })

  candidates = []
  rank_histogram: dict[int, int] = {}
  gf3_rank_histogram: dict[int, int] = {}
  gf5_rank_histogram: dict[int, int] = {}
  fixed_gf3_basis = _gf3_basis(fixed) if args.sound_gf3_filter else None
  fixed_gf5_basis = _gfp_basis(fixed, 5) if args.sound_gf5_filter else None
  for (first, second), provenance in pairs.items():
    extension = [
      first, second,
      *(column & first for column in inputs),
      *(column & second for column in inputs),
      residual & first, residual & second, first & second,
    ]
    rank = _gf2_rank([*fixed, *extension])
    rank_histogram[rank] = rank_histogram.get(rank, 0) + 1
    gf3_rank = (_gf3_extended_rank(fixed_gf3_basis, extension)
                if fixed_gf3_basis is not None else -1)
    if gf3_rank >= 0:
      gf3_rank_histogram[gf3_rank] = gf3_rank_histogram.get(gf3_rank, 0) + 1
    gf5_rank = (_gfp_extended_rank(fixed_gf5_basis, extension, 5)
                if fixed_gf5_basis is not None else -1)
    if gf5_rank >= 0:
      gf5_rank_histogram[gf5_rank] = gf5_rank_histogram.get(gf5_rank, 0) + 1
    if args.minimum_gf2_rank <= rank <= args.maximum_gf2_rank and (
        not args.sound_gf3_filter or gf3_rank < 46) and (
        not args.sound_gf5_filter or gf5_rank < 46):
      candidates.append((rank, gf3_rank, gf5_rank, first, second, provenance))

  all_candidates = sorted(candidates)
  manifest_candidates = all_candidates[:args.candidate_manifest_limit]
  if args.candidate_manifest_per_rank:
    by_rank: dict[int, list[tuple]] = {}
    for candidate in all_candidates:
      by_rank.setdefault(candidate[0], []).append(candidate)
    manifest_candidates = []
    for rank in sorted(by_rank):
      group = by_rank[rank]
      count = min(args.candidate_manifest_per_rank, len(group))
      indices = ([0] if count == 1 else [
        round(index * (len(group) - 1) / (count - 1))
        for index in range(count)
      ])
      manifest_candidates.extend(group[index] for index in indices)
  candidate_manifest = [{
    **provenance,
    "gf2_feature_rank": rank,
    "gf3_feature_rank": gf3_rank,
    "gf5_feature_rank": gf5_rank,
    "output_truth_codes": [first, second],
  } for rank, gf3_rank, gf5_rank, first, second, provenance
    in manifest_candidates]
  candidates = all_candidates[args.shard_index::args.shard_count]
  hits = []
  for rank, gf3_rank, gf5_rank, first, second, provenance in candidates:
    if args.rank_only:
      continue
    truth_words = tuple(
      ((residual >> word) & 1)
      | (((first >> word) & 1) << 1)
      | (((second >> word) & 1) << 2)
      for word in range(64)
    )
    coefficients = exact_cell_separator(truth_words, 6, 3)
    if coefficients is None:
      continue
    verify_cell(truth_words, coefficients, 6, 3)
    hits.append({
      **provenance, "gf2_feature_rank": rank, "gf3_feature_rank": gf3_rank,
      "gf5_feature_rank": gf5_rank,
      "truth_words": list(truth_words), "coefficients": list(coefficients),
      "max_abs_coefficient": max(map(abs, coefficients)),
      "nnz": sum(value != 0 for value in coefficients),
    })
    print("SAT " + json.dumps(hits[-1]), flush=True)

  record = {
    "format": "cryptoqubo.dyadic-residual-vector-cell-closure.v1",
    "source": str(args.target), "gauge": gauge,
    "base_state_count": len(states), "vector_cell_count": len(cells),
    "composed_application_count": len(cells) * len(tuple(itertools.combinations(states, 3))),
    "distinct_output_pairs": len(pairs),
    "gf2_rank_histogram": rank_histogram,
    "gf3_rank_histogram": gf3_rank_histogram,
    "gf5_rank_histogram": gf5_rank_histogram,
    "maximum_gf2_rank_tested": args.maximum_gf2_rank,
    "minimum_gf2_rank_tested": args.minimum_gf2_rank,
    "sound_gf3_filter": args.sound_gf3_filter,
    "sound_gf5_filter": args.sound_gf5_filter,
    "rank_only": args.rank_only,
    "shard_index": args.shard_index, "shard_count": args.shard_count,
    "all_shard_candidate_count": len(all_candidates),
    "candidate_manifest": candidate_manifest,
    "selected_candidate_count": len(candidates),
    "exact_pairs_tested": 0 if args.rank_only else len(candidates),
    "sat_count": len(hits),
    "hits": hits, "elapsed_seconds": time.monotonic() - started,
    "scope_note": (
      "GF(2) feature rank is only a ranking filter. Full rank modulo 3 is a "
      "sound rational full-rank certificate when a finite-field filter is enabled; "
      "every surviving pair receives an exact rational separator."
    ),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "distinct_output_pairs": len(pairs),
    "selected_candidate_count": len(candidates),
    "exact_pairs_tested": 0 if args.rank_only else len(candidates),
    "sat_count": len(hits), "elapsed_seconds": record["elapsed_seconds"],
  }, indent=2))


if __name__ == "__main__":
  main()
