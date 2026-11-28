#!/usr/bin/env python3
"""Shard an exact structural fourth-coordinate search for width-six square.

The scaffold is an exact two-bit width-five codebook lifted to width six.
``x2*x5`` is retained as the third coordinate because it alone breaks every
remaining four-row trade for the periodic known scaffold.  Each structural
product/carry candidate is then tested as a fixed fourth coordinate by the
complete global exposure oracle.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.binary_square_branch_lift import (
  branch_permuted_square_supports,
)
from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo
from compiler.trade_qubo import octahedral_trade_hyperedges
from sat_qubo.binary_square import (
  KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS,
  SCHOOLBOOK_CARRY_BINARY_SQUARE_AUXILIARY_SUPPORTS,
  binary_square_auxiliary_columns,
  binary_square_relation_table,
)
from scripts.analyze_binary_square_schoolbook_collapse import (
  _structural_columns,
)


def _permutation(text: str) -> tuple[int, ...]:
  try:
    values = tuple(int(value) for value in text.split(","))
  except ValueError as error:
    raise argparse.ArgumentTypeError(
      "permutation must be four comma-separated integers"
    ) from error
  if tuple(sorted(values)) != (0, 1, 2, 3):
    raise argparse.ArgumentTypeError(
      "permutation must contain states 0,1,2,3 once"
    )
  return values


def _scaffold_supports(
    kind: str,
    permutation: tuple[int, ...],
) -> tuple[tuple[int, ...], ...]:
  source = (
    KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS[5]
    if kind == "known"
    else SCHOOLBOOK_CARRY_BINARY_SQUARE_AUXILIARY_SUPPORTS[5]
  )
  return branch_permuted_square_supports(5, permutation, source)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument(
    "--scaffold",
    choices=("known", "product-carry"),
    default="known",
  )
  parser.add_argument(
    "--permutation",
    type=_permutation,
    default=(0, 1, 2, 3),
  )
  parser.add_argument("--mandatory", default="x2*x5")
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--candidate-offset", type=int, default=0)
  parser.add_argument("--candidate-limit", type=int)
  parser.add_argument("--attempt-time", type=float, default=300)
  parser.add_argument("--checkpoint", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shard_count:
    raise ValueError("shard index must be smaller than shard count")

  width = 6
  table = binary_square_relation_table(width)
  trades = octahedral_trade_hyperedges(table, 3 * width)
  bank = _structural_columns(width, table)
  bank_by_name = dict(bank)
  try:
    mandatory = bank_by_name[args.mandatory]
  except KeyError as error:
    raise ValueError(
      f"unknown mandatory coordinate {args.mandatory!r}"
    ) from error
  supports = _scaffold_supports(args.scaffold, args.permutation)
  scaffold = binary_square_auxiliary_columns(width, supports)
  base_columns = (*scaffold, mandatory)
  active_before = tuple(
    edge for edge in trades
    if all(
      sum(column[row] for row in edge) % 2 == 0
      for column in scaffold
    )
  )
  active_after = tuple(
    edge for edge in trades
    if all(
      sum(column[row] for row in edge) % 2 == 0
      for column in base_columns
    )
  )

  candidates = tuple(
    (name, column)
    for name, column in bank
    if name != args.mandatory
    and column not in scaffold
    and tuple(1 ^ bit for bit in column) not in scaffold
    and all(
      sum(column[row] for row in edge) % 2
      for edge in active_after
    )
  )
  candidates = tuple(
    candidate for index, candidate in enumerate(candidates)
    if index % args.shard_count == args.shard_index
  )
  candidates = candidates[args.candidate_offset:]
  if args.candidate_limit is not None:
    candidates = candidates[:args.candidate_limit]

  payload: dict[str, object]
  if args.checkpoint.exists():
    payload = json.loads(args.checkpoint.read_text(encoding="utf-8"))
    expected = {
      "scaffold": args.scaffold,
      "permutation": list(args.permutation),
      "mandatory": args.mandatory,
      "shard_index": args.shard_index,
      "shard_count": args.shard_count,
    }
    for key, value in expected.items():
      if payload.get(key) != value:
        raise ValueError(f"checkpoint has a different {key}")
  else:
    payload = {
      "relation": "unsigned-binary-square",
      "width": width,
      "construction": (
        "lifted-width5-two-bit-scaffold-plus-fixed-product-"
        "plus-one-structural-coordinate"
      ),
      "scaffold": args.scaffold,
      "permutation": args.permutation,
      "scaffold_supports": supports,
      "mandatory": args.mandatory,
      "trade_hyperedges": len(trades),
      "active_trades_before_mandatory": len(active_before),
      "active_trades_after_mandatory": len(active_after),
      "structural_bank_size": len(bank),
      "shard_candidates": len(candidates),
      "shard_index": args.shard_index,
      "shard_count": args.shard_count,
      "attempts": [],
      "status": "running",
    }
  completed = {
    str(attempt["candidate"]) for attempt in payload["attempts"]
  }
  started = perf_counter()
  for name, column in candidates:
    if name in completed:
      continue
    result = synthesize_fixed_witness_qubo(
      table,
      3 * width,
      (*base_columns, column),
      time_limit=args.attempt_time,
      maximum_iterations=2000,
      cut_batch_size=4096,
    )
    attempt: dict[str, object] = {
      "candidate": name,
      "status": result.status,
      "iterations": result.iterations,
      "cuts": result.cuts,
      "seconds": result.elapsed,
      "message": result.message,
    }
    if result.coefficients is not None:
      output_bits = 2 * width
      candidate_support = tuple(
        index >> output_bits
        for index, bit in enumerate(column)
        if bit and table[index]
      )
      mandatory_support = tuple(
        index >> output_bits
        for index, bit in enumerate(mandatory)
        if bit and table[index]
      )
      coefficients = result.coefficients
      attempt["all_supports"] = (
        *supports,
        mandatory_support,
        candidate_support,
      )
      attempt["coefficients"] = coefficients
      attempt["metrics"] = {
        "semantic_variables": 3 * width,
        "auxiliary_variables": 4,
        "total_variables": 3 * width + 4,
        "nonzero_coefficients": sum(
          coefficient != 0 for coefficient in coefficients
        ),
        "maximum_absolute_coefficient": max(
          map(abs, coefficients), default=0
        ),
      }
      payload["solution"] = attempt
      payload["status"] = "sat"
    payload["attempts"].append(attempt)
    payload["elapsed"] = perf_counter() - started
    args.checkpoint.parent.mkdir(parents=True, exist_ok=True)
    args.checkpoint.write_text(
      json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({
      "shard": args.shard_index,
      "candidate": name,
      "status": result.status,
      "seconds": result.elapsed,
    }), flush=True)
    if result.coefficients is not None:
      return

  payload["status"] = "exhausted"
  payload["elapsed"] = perf_counter() - started
  args.checkpoint.parent.mkdir(parents=True, exist_ok=True)
  args.checkpoint.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )


if __name__ == "__main__":
  main()
