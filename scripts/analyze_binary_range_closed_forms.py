#!/usr/bin/env python3
"""Audit solver-free binary-range formulas against exact trade data."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
from time import perf_counter

from compiler.atom_qubo import verify_atom_qubo_encoding
from compiler.range_qubo import (
  binary_prefix_sparse_qubo,
  binary_range_nested_endpoint_qubo,
  binary_range_sparse_endpoint_qubo,
)
from compiler.trade_qubo import minimum_trade_syndrome_width


def _load_widths(path: Path | None) -> dict[tuple[int, int], int]:
  if path is None:
    return {}
  payload = json.loads(path.read_text())
  return {
    (result["lower"], result["upper"]): result["construction_width"]
    for result in payload["results"]
  }


def _load_trade_widths(path: Path | None) -> dict[tuple[int, int], int]:
  if path is None:
    return {}
  payload = json.loads(path.read_text())
  return {
    (result["lower"], result["upper"]): result["trade_width"]
    for result in payload["results"]
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--bits", type=int, default=6)
  parser.add_argument("--atlas", type=Path)
  parser.add_argument("--trade-widths", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if args.bits < 1:
    parser.error("--bits must be positive")
  started = perf_counter()
  limit = 1 << args.bits
  atlas = _load_widths(args.atlas)
  trade_widths = _load_trade_widths(args.trade_widths)

  prefix_results = []
  four_set_bit_cross = Counter()
  for cutoff in range(1, limit + 1):
    positions = tuple(
      position for position in range(args.bits)
      if (cutoff >> position) & 1
    )
    row = {
      "cutoff": cutoff,
      "binary": f"{cutoff:0{args.bits + 1}b}",
      "set_bit_positions": list(positions),
      "popcount": cutoff.bit_count(),
    }
    try:
      encoding = binary_prefix_sparse_qubo(args.bits, cutoff)
    except ValueError:
      row["sparse_formula_status"] = "outside-family"
    else:
      table = tuple(value < cutoff for value in range(limit))
      verified, message = verify_atom_qubo_encoding(table, encoding)
      if not verified:
        raise AssertionError(f"cutoff {cutoff}: {message}")
      row.update({
        "sparse_formula_status": "verified",
        "sparse_formula_auxiliaries": encoding.auxiliary_count,
        "sparse_formula_maximum_coefficient": max(
          map(abs, encoding.coefficients or (0,))
        ),
      })
    if cutoff < limit and cutoff.bit_count() == 4:
      bottom_three_consecutive = (
        positions[1] == positions[0] + 1
        and positions[2] == positions[1] + 1
      )
      coloring = minimum_trade_syndrome_width(
        tuple(value < cutoff for value in range(limit)),
        args.bits,
        1,
      )
      one_auxiliary_trade_sat = coloring.status == "sat"
      four_set_bit_cross[
        (bottom_three_consecutive, one_auxiliary_trade_sat)
      ] += 1
      row.update({
        "bottom_three_set_bits_consecutive": bottom_three_consecutive,
        "one_auxiliary_trade_status": coloring.status,
        "trade_hyperedges": len(coloring.hyperedges),
      })
    prefix_results.append(row)

  sparse_counts = Counter()
  nested_counts = Counter()
  sparse_formula_minus_atlas = Counter()
  sparse_exact_at_trade_width = []
  sparse_improvements = []
  sparse_verified = 0
  for lower in range(limit):
    for upper in range(lower, limit):
      nested = binary_range_nested_endpoint_qubo(args.bits, lower, upper)
      nested_counts[nested.auxiliary_count] += 1
      try:
        sparse = binary_range_sparse_endpoint_qubo(args.bits, lower, upper)
      except ValueError:
        sparse_counts["outside-family"] += 1
        continue
      table = tuple(lower <= value <= upper for value in range(limit))
      verified, message = verify_atom_qubo_encoding(table, sparse)
      if not verified:
        raise AssertionError(f"range [{lower}, {upper}]: {message}")
      sparse_verified += 1
      width = sparse.auxiliary_count
      sparse_counts[str(width)] += 1
      old_width = atlas.get((lower, upper))
      if old_width is not None:
        sparse_formula_minus_atlas[width - old_width] += 1
        if width < old_width:
          sparse_improvements.append({
            "lower": lower,
            "upper": upper,
            "atlas_auxiliaries": old_width,
            "formula_auxiliaries": width,
            "trade_width": trade_widths.get((lower, upper)),
          })
      trade_width = trade_widths.get((lower, upper))
      if trade_width == width:
        sparse_exact_at_trade_width.append({
          "lower": lower,
          "upper": upper,
          "auxiliaries": width,
        })

  payload = {
    "schema": "binary-range-closed-form-audit-v1",
    "bits": args.bits,
    "range_count": limit * (limit + 1) // 2,
    "elapsed_seconds": perf_counter() - started,
    "theorems": {
      "zero_auxiliary_prefix": (
        "[0,c-1] is auxiliary-free iff popcount(c) <= 2"
      ),
      "three_set_bit_prefix": (
        "popcount(c) = 3 has exact auxiliary minimum one"
      ),
      "four_set_bit_observation": (
        "one auxiliary is possible iff the three least-significant set "
        "positions are consecutive; the converse has symbolic odd trade cores"
      ),
    },
    "four_set_bit_rule_crosscheck": {
      f"predicted_{predicted}_trade_sat_{actual}": count
      for (predicted, actual), count in sorted(four_set_bit_cross.items())
    },
    "prefix_results": prefix_results,
    "sparse_endpoint_formula": {
      "verified_ranges": sparse_verified,
      "width_counts": dict(sorted(sparse_counts.items())),
      "formula_minus_atlas": {
        str(difference): count
        for difference, count in sorted(sparse_formula_minus_atlas.items())
      },
      "matches_trade_lower_bound": len(sparse_exact_at_trade_width),
      "exact_ranges": sparse_exact_at_trade_width,
      "improves_atlas_count": len(sparse_improvements),
      "improvements": sparse_improvements,
    },
    "general_nested_endpoint_formula_width_counts": {
      str(width): count for width, count in sorted(nested_counts.items())
    },
    "warning": (
      "The sparse formula is globally optimal only when its width matches a "
      "sound trade lower bound. The nested formula is a universal direct "
      "construction, not a global auxiliary-minimum theorem."
    ),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
  temporary.replace(args.output)
  print(args.output)


if __name__ == "__main__":
  main()
