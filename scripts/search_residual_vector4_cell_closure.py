#!/usr/bin/env python3
"""Compose the 4x2 cell catalog against the exact dyadic residual."""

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

from scripts.run_residual_composite_seed_portfolio import _columns, FULL  # noqa: E402
from scripts.search_joint_dyadic_vector_cell import (  # noqa: E402
  exact_cell_separator, verify_cell,
)


def _gf2_basis(columns: list[int]) -> dict[int, int]:
  pivots: dict[int, int] = {}
  for column in columns:
    value = column
    while value:
      pivot = value.bit_length() - 1
      if pivot not in pivots:
        pivots[pivot] = value
        break
      value ^= pivots[pivot]
  return pivots


def _gf2_extended_rank(fixed: dict[int, int], columns: list[int]) -> int:
  pivots = fixed.copy()
  for column in columns:
    value = column
    while value:
      pivot = value.bit_length() - 1
      if pivot not in pivots:
        pivots[pivot] = value
        break
      value ^= pivots[pivot]
  return len(pivots)


def _truth_column(inputs: tuple[int, ...], code: int) -> int:
  result = 0
  for word in range(64):
    pattern = sum(
      ((column >> word) & 1) << bit for bit, column in enumerate(inputs)
    )
    result |= ((code >> pattern) & 1) << word
  return result


def _cell_codes(catalog_dir: Path) -> tuple[tuple[int, int], ...]:
  result = set()
  for path in sorted(catalog_dir.glob("shard_*.json")):
    payload = json.loads(path.read_text(encoding="utf-8"))
    result.update(tuple(map(int, cell["output_truth_codes"]))
                  for cell in payload["cells"])
  return tuple(sorted(result))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("target", type=Path)
  parser.add_argument("--vector4-catalog-dir", type=Path, required=True)
  parser.add_argument("--minimum-gf2-rank", type=int, default=0)
  parser.add_argument("--maximum-gf2-rank", type=int, default=32)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shard_count:
    parser.error("invalid shard index/count")

  source = json.loads(args.target.read_text(encoding="utf-8"))
  residual = int(source["first_support_gauge_truth_candidates"][0]["truth_code"])
  inputs = tuple(
    sum(((word >> bit) & 1) << word for word in range(64))
    for bit in range(6)
  )
  fixed_columns = [
    FULL, *inputs, residual,
    *(inputs[left] & inputs[right]
      for left in range(6) for right in range(left + 1, 6)),
    *(column & residual for column in inputs),
  ]
  fixed_basis = _gf2_basis(fixed_columns)
  states = _columns()
  windows = tuple(itertools.combinations(tuple(states), 4))
  selected_windows = windows[args.shard_index::args.shard_count]
  cells = _cell_codes(args.vector4_catalog_dir)

  seen: set[tuple[int, int]] = set()
  rank_histogram: dict[int, int] = {}
  exact_tested = 0
  hits = []
  started = time.monotonic()
  unique_scalar_codes = sorted({code for cell in cells for code in cell})
  for window_index, names in enumerate(selected_windows):
    selected = tuple(states[name] for name in names)
    cache = {code: _truth_column(selected, code) for code in unique_scalar_codes}
    for first_code, second_code in cells:
      first, second = cache[first_code], cache[second_code]
      pair = tuple(sorted((
        min(first, first ^ FULL), min(second, second ^ FULL),
      )))
      if pair in seen:
        continue
      seen.add(pair)
      first, second = pair
      extension = [
        first, second,
        *(column & first for column in inputs),
        *(column & second for column in inputs),
        residual & first, residual & second, first & second,
      ]
      rank = _gf2_extended_rank(fixed_basis, extension)
      rank_histogram[rank] = rank_histogram.get(rank, 0) + 1
      if not args.minimum_gf2_rank <= rank <= args.maximum_gf2_rank:
        continue
      exact_tested += 1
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
      hit = {
        "state_window": list(names),
        "source_cell_codes": [first_code, second_code],
        "output_truth_codes": [first, second], "gf2_feature_rank": rank,
        "truth_words": list(truth_words), "coefficients": list(coefficients),
        "max_abs_coefficient": max(map(abs, coefficients)),
        "nnz": sum(value != 0 for value in coefficients),
      }
      hits.append(hit)
      print("SAT " + json.dumps(hit), flush=True)
    print(json.dumps({
      "window": window_index + 1, "of": len(selected_windows),
      "unique_pairs": len(seen), "exact_tested": exact_tested,
      "sat": len(hits),
    }), flush=True)

  payload = {
    "format": "cryptoqubo.dyadic-residual-vector4-cell-closure.v1",
    "target": str(args.target), "catalog": str(args.vector4_catalog_dir),
    "catalog_cell_count": len(cells), "global_window_count": len(windows),
    "shard_window_count": len(selected_windows),
    "shard_index": args.shard_index, "shard_count": args.shard_count,
    "unique_composed_pairs": len(seen), "gf2_rank_histogram": rank_histogram,
    "maximum_gf2_rank_tested": args.maximum_gf2_rank,
    "minimum_gf2_rank_tested": args.minimum_gf2_rank,
    "exact_pairs_tested": exact_tested, "sat_count": len(hits), "hits": hits,
    "elapsed_seconds": time.monotonic() - started,
    "scope_note": (
      "Complete at the stated GF(2)-rank tier for the restricted 4x2 catalog "
      "having at least one independently scalar-exposable projection."
    ),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, separators=(",", ":")) + "\n",
                       encoding="utf-8")
  temporary.replace(args.output)


if __name__ == "__main__":
  main()
