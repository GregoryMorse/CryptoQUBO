#!/usr/bin/env python3
"""Lift a direct binary-square codebook by one explicit low-bit state."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.refinement_cegar_qubo import (
  OneBitRefinementConflict,
  synthesize_one_bit_refinement_qubo,
)
from compiler.trade_qubo import octahedral_trade_hyperedges
from sat_qubo.binary_square import (
  HISTORICAL_BINARY_SQUARE_AUXILIARY_SUPPORTS,
  KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS,
  binary_square_auxiliary_columns,
  binary_square_relation_table,
)


def _parse_support(text: str) -> tuple[int, ...]:
  try:
    return tuple(int(value) for value in text.split(",") if value)
  except ValueError as error:
    raise argparse.ArgumentTypeError("support must be comma-separated integers") from error


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("width", type=int)
  parser.add_argument(
    "--source-codebook",
    choices=("known", "historical"),
    default="known",
    help="source-width auxiliary supports to lift (default: known nested codebook)",
  )
  parser.add_argument(
    "--source-supports-json",
    type=Path,
    help="override the source codebook with all_supports from a certificate",
  )
  parser.add_argument("--time-limit", type=float, default=300)
  parser.add_argument("--maximum-iterations", type=int, default=100_000)
  parser.add_argument("--cut-batch-size", type=int, default=4096)
  parser.add_argument(
    "--seed-support",
    type=_parse_support,
    help="preferred support of the new coordinate on valid x values",
  )
  parser.add_argument(
    "--maximum-seed-distance",
    type=int,
    help="maximum number of valid x labels that may differ from the seed",
  )
  parser.add_argument(
    "--resume-conflicts",
    type=Path,
    help="reuse exact Farkas conflicts from an earlier result JSON",
  )
  parser.add_argument(
    "--no-trade-constraints",
    action="store_true",
    help="disable exact four-row moment-trade parity constraints",
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  source_width = args.width - 1
  if args.source_supports_json is not None:
    source_payload = json.loads(
      args.source_supports_json.read_text(encoding="utf-8")
    )
    certificate_width = int(source_payload.get(
      "target_width", source_payload.get("width", source_width)
    ))
    if certificate_width != source_width:
      raise ValueError(
        "the source certificate width does not precede the target width"
      )
    source_supports = tuple(
      tuple(map(int, support)) for support in source_payload["all_supports"]
    )
    source_codebook = str(args.source_supports_json)
  else:
    codebooks = (
      KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS
      if args.source_codebook == "known"
      else HISTORICAL_BINARY_SQUARE_AUXILIARY_SUPPORTS
    )
    if source_width not in codebooks:
      raise ValueError("the preceding width has no checked-in codebook")
    source_supports = codebooks[source_width]
    source_codebook = args.source_codebook
  low_mask = (1 << source_width) - 1
  lifted_supports = tuple(
    tuple(
      x for x in range(1 << args.width)
      if (x & low_mask) in frozenset(support)
    )
    for support in source_supports
  )
  table = binary_square_relation_table(args.width)
  scaffold = binary_square_auxiliary_columns(args.width, lifted_supports)
  seed_column = None
  if args.seed_support is not None:
    seed = frozenset(args.seed_support)
    output_bits = 2 * args.width
    seed_column = tuple(
      int(valid and (index >> output_bits) in seed)
      for index, valid in enumerate(table)
    )
  elif args.maximum_seed_distance is not None:
    raise ValueError("--maximum-seed-distance requires --seed-support")
  trade_hyperedges = (
    ()
    if args.no_trade_constraints
    else octahedral_trade_hyperedges(table, 3 * args.width)
  )
  active_trade_hyperedges = tuple(
    edge for edge in trade_hyperedges
    if all(sum(column[row] for row in edge) % 2 == 0 for column in scaffold)
  )
  inherited_conflicts = ()
  if args.resume_conflicts is not None:
    previous = json.loads(args.resume_conflicts.read_text(encoding="utf-8"))
    inherited_conflicts = tuple(
      OneBitRefinementConflict(
        tuple(
          (int(original), int(bit))
          for original, bit in conflict["choices"]
        ),
        tuple(int(row) for row in conflict["lower_rows"]),
      )
      for conflict in previous.get("conflicts", ())
    )

  def report(event: str, details: dict[str, int | float]) -> None:
    print(json.dumps({"event": event, **details}), flush=True)

  result = synthesize_one_bit_refinement_qubo(
    table,
    3 * args.width,
    scaffold,
    time_limit=args.time_limit,
    maximum_iterations=args.maximum_iterations,
    cut_batch_size=args.cut_batch_size,
    seed_column=seed_column,
    maximum_seed_distance=args.maximum_seed_distance,
    initial_conflicts=inherited_conflicts,
    trade_hyperedges=trade_hyperedges,
    progress=report,
  )
  output_bits = 2 * args.width
  refinement_support = tuple(
    index >> output_bits
    for index, value in enumerate(result.refinement_column)
    if value and table[index]
  )
  payload: dict[str, object] = {
    "relation": "unsigned-binary-square",
    "source_width": source_width,
    "target_width": args.width,
    "source_codebook": source_codebook,
    "construction": "periodic-low-bit-scaffold-plus-one-free-coordinate",
    "source_supports": source_supports,
    "lifted_supports": lifted_supports,
    "seed_support": args.seed_support,
    "maximum_seed_distance": args.maximum_seed_distance,
    "inherited_conflicts": len(inherited_conflicts),
    "trade_hyperedges": len(trade_hyperedges),
    "active_trade_hyperedges": len(active_trade_hyperedges),
    "refinement_support": refinement_support,
    "status": result.status,
    "sat_iterations": result.sat_iterations,
    "coefficient_checks": result.coefficient_checks,
    "lower_rows": result.lower_rows,
    "seconds": result.elapsed,
    "message": result.message,
    "conflicts": [asdict(conflict) for conflict in result.conflicts],
  }
  if result.encoding is not None and result.encoding.coefficients is not None:
    coefficients = result.encoding.coefficients
    payload["all_supports"] = lifted_supports + (refinement_support,)
    payload["coefficients"] = coefficients
    payload["metrics"] = {
      "semantic_variables": 3 * args.width,
      "auxiliary_variables": len(lifted_supports) + 1,
      "total_variables": 3 * args.width + len(lifted_supports) + 1,
      "nonzero_coefficients": sum(value != 0 for value in coefficients),
      "maximum_absolute_coefficient": max(map(abs, coefficients), default=0),
    }

  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
    print(args.output)


if __name__ == "__main__":
  main()
