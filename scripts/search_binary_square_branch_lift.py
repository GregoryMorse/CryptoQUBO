#!/usr/bin/env python3
"""Search branch-renamed lifts of the optimal width-five square codebook.

The old structural lift copied both width-five auxiliary coordinates
periodically and searched only one new coordinate.  Here the lower half keeps
the known codebook while the new high-input-bit branch may use any permutation
of its four states.  Every candidate still uses only two scaffold coordinates;
one unrestricted refinement coordinate therefore tests a three-auxiliary
width-six square directly.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.binary_square_branch_lift import (
  branch_permuted_square_supports,
  two_bit_branch_permutations,
)
from compiler.refinement_cegar_qubo import synthesize_one_bit_refinement_qubo
from compiler.trade_qubo import octahedral_trade_hyperedges
from sat_qubo.binary_square import (
  SCHOOLBOOK_CARRY_BINARY_SQUARE_AUXILIARY_SUPPORTS,
  binary_square_auxiliary_columns,
  binary_square_relation_table,
)


def _product_carry_source_supports() -> tuple[tuple[int, ...], ...]:
  return SCHOOLBOOK_CARRY_BINARY_SQUARE_AUXILIARY_SUPPORTS[5]


def _ranked_candidates(
    width: int,
    source_supports=None,
):
  source_width = width - 1
  table = binary_square_relation_table(width)
  trades = octahedral_trade_hyperedges(table, 3 * width)
  candidates = []
  for permutation in two_bit_branch_permutations():
    supports = branch_permuted_square_supports(
      source_width, permutation, source_supports
    )
    columns = binary_square_auxiliary_columns(width, supports)
    active = tuple(
      edge for edge in trades
      if all(sum(column[row] for row in edge) % 2 == 0
             for column in columns)
    )
    moved_states = sum(
      source != target
      for source, target in enumerate(permutation)
    )
    candidates.append((
      len(active),
      moved_states,
      permutation,
      supports,
      columns,
    ))
  return table, trades, tuple(sorted(candidates, key=lambda item: item[:3]))


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--width", type=int, default=6)
  parser.add_argument(
    "--source-codebook",
    choices=("known", "product-carry"),
    default="known",
  )
  parser.add_argument("--attempt-time", type=float, default=120)
  parser.add_argument("--candidate-limit", type=int, default=24)
  parser.add_argument("--candidate-offset", type=int, default=0)
  parser.add_argument("--maximum-iterations", type=int, default=100_000)
  parser.add_argument("--cut-batch-size", type=int, default=4096)
  parser.add_argument(
    "--fixed-high-product",
    action="store_true",
    help=(
      "fix the refinement to x2*x5; this is the unique schoolbook-product "
      "coordinate satisfying every active trade for all branch permutations"
    ),
  )
  parser.add_argument(
    "--high-product-radius",
    type=int,
    help=(
      "prefer x2*x5 and permit this many valid-input labels to flip; "
      "omitting the bound leaves the refinement unrestricted"
    ),
  )
  parser.add_argument("--rank-only", action="store_true")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.width != 6:
    raise ValueError(
      "the checked-in two-bit source codebook currently targets width 5"
    )

  source_supports = (
    _product_carry_source_supports()
    if args.source_codebook == "product-carry" else None
  )
  table, trades, ranked = _ranked_candidates(args.width, source_supports)
  ranking = [
    {
      "rank": rank,
      "permutation": permutation,
      "active_trade_hyperedges": active,
      "moved_states": moved,
      "supports": supports,
    }
    for rank, (active, moved, permutation, supports, _columns)
    in enumerate(ranked)
  ]
  payload: dict[str, object] = {
    "relation": "unsigned-binary-square",
    "source_width": args.width - 1,
    "source_codebook": args.source_codebook,
    "source_supports": source_supports,
    "target_width": args.width,
    "construction": (
      "branch-local-permutation-of-two-bit-codebook-plus-one-free-bit"
    ),
    "auxiliary_target": 3,
    "refinement": (
      "x2*x5"
      if args.fixed_high_product
      else (
        f"x2*x5 radius {args.high_product_radius}"
        if args.high_product_radius is not None else "unrestricted"
      )
    ),
    "trade_hyperedges": len(trades),
    "ranking": ranking,
    "attempts": [],
    "status": "ranked" if args.rank_only else "running",
  }

  def save() -> None:
    rendered = json.dumps(payload, indent=2) + "\n"
    if args.output is None:
      if payload["status"] != "running":
        print(rendered, end="")
    else:
      args.output.parent.mkdir(parents=True, exist_ok=True)
      args.output.write_text(rendered, encoding="utf-8")

  if args.rank_only:
    save()
    return

  selected = ranked[
    args.candidate_offset:
    args.candidate_offset + args.candidate_limit
  ]
  started = perf_counter()
  seed_column = None
  if args.fixed_high_product or args.high_product_radius is not None:
    output_bits = 2 * args.width
    seed_column = tuple(
      int(
        valid
        and (index >> output_bits) >> 2 & 1
        and (index >> output_bits) >> 5 & 1
      )
      for index, valid in enumerate(table)
    )
  for rank_offset, (
      active_count,
      moved_states,
      permutation,
      supports,
      columns,
  ) in enumerate(selected, start=args.candidate_offset):
    def report(event: str, details: dict[str, int | float]) -> None:
      print(json.dumps({
        "rank": rank_offset,
        "permutation": permutation,
        "event": event,
        **details,
      }), flush=True)

    result = synthesize_one_bit_refinement_qubo(
      table,
      3 * args.width,
      columns,
      seed_column=seed_column,
      maximum_seed_distance=(
        0 if args.fixed_high_product else args.high_product_radius
      ),
      trade_hyperedges=trades,
      time_limit=args.attempt_time,
      maximum_iterations=args.maximum_iterations,
      cut_batch_size=args.cut_batch_size,
      progress=report,
    )
    output_bits = 2 * args.width
    refinement_support = tuple(
      index >> output_bits
      for index, bit in enumerate(result.refinement_column)
      if bit and table[index]
    )
    attempt: dict[str, object] = {
      "rank": rank_offset,
      "permutation": permutation,
      "active_trade_hyperedges": active_count,
      "moved_states": moved_states,
      "scaffold_supports": supports,
      "status": result.status,
      "sat_iterations": result.sat_iterations,
      "coefficient_checks": result.coefficient_checks,
      "lower_rows": result.lower_rows,
      "seconds": result.elapsed,
      "message": result.message,
      "conflicts": [asdict(conflict) for conflict in result.conflicts],
    }
    if refinement_support:
      attempt["refinement_support"] = refinement_support
    if result.encoding is not None and result.encoding.coefficients is not None:
      coefficients = result.encoding.coefficients
      attempt["all_supports"] = (*supports, refinement_support)
      attempt["coefficients"] = coefficients
      attempt["metrics"] = {
        "semantic_variables": 3 * args.width,
        "auxiliary_variables": 3,
        "total_variables": 3 * args.width + 3,
        "nonzero_coefficients": sum(value != 0 for value in coefficients),
        "maximum_absolute_coefficient": max(
          map(abs, coefficients), default=0
        ),
      }
      payload["solution"] = attempt
      payload["status"] = "sat"
    payload["attempts"].append(attempt)
    payload["elapsed"] = perf_counter() - started
    save()
    print(json.dumps({
      "rank": rank_offset,
      "permutation": permutation,
      "active_trades": active_count,
      "status": result.status,
      "conflicts": len(result.conflicts),
      "seconds": result.elapsed,
    }), flush=True)
    if result.encoding is not None:
      return

  payload["status"] = "exhausted"
  save()


if __name__ == "__main__":
  main()
