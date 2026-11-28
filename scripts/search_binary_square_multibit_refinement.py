#!/usr/bin/env python3
"""Search binary-square auxiliary codebooks with SAT/Farkas refinement."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.multibit_refinement_cegar_qubo import (
  MultiBitRefinementConflict,
  synthesize_multibit_refinement_qubo,
)
from compiler.trade_qubo import octahedral_trade_hyperedges
from sat_qubo.binary_square import (
  KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS,
  binary_square_auxiliary_columns,
  binary_square_relation_table,
)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("width", type=int)
  parser.add_argument("--scaffold-width", type=int, default=4)
  parser.add_argument("--free-bits", type=int, default=2)
  parser.add_argument("--seed-supports-json", type=Path)
  parser.add_argument("--minimum-seed-distance", type=int, default=0)
  parser.add_argument("--maximum-seed-distance", type=int)
  parser.add_argument(
    "--optimize-seed-distance",
    action="store_true",
    help="use incremental weighted MaxSAT to search labels by exact distance",
  )
  parser.add_argument("--resume-conflicts", type=Path)
  parser.add_argument("--time-limit", type=float, default=14_400)
  parser.add_argument("--maximum-iterations", type=int, default=100_000)
  parser.add_argument("--cut-batch-size", type=int, default=4096)
  parser.add_argument("--no-trade-constraints", action="store_true")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  if args.scaffold_width not in KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS:
    raise ValueError("the requested scaffold width has no known codebook")
  if not 1 <= args.scaffold_width <= args.width:
    raise ValueError("scaffold width must not exceed target width")

  table = binary_square_relation_table(args.width)
  source_supports = KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS[
    args.scaffold_width
  ]
  low_mask = (1 << args.scaffold_width) - 1
  lifted_supports = tuple(
    tuple(
      x for x in range(1 << args.width)
      if (x & low_mask) in frozenset(support)
    )
    for support in source_supports
  )
  scaffold = binary_square_auxiliary_columns(args.width, lifted_supports)

  seed_columns = None
  seed_description = None
  if args.seed_supports_json is not None:
    seed_payload = json.loads(
      args.seed_supports_json.read_text(encoding="utf-8")
    )
    seed_width = int(seed_payload.get(
      "target_width", seed_payload.get("width", args.width - 1)
    ))
    all_seed_supports = tuple(
      tuple(map(int, support)) for support in seed_payload["all_supports"]
    )
    raw_free_supports = all_seed_supports[
      len(source_supports):len(source_supports) + args.free_bits
    ]
    if len(raw_free_supports) != args.free_bits:
      raise ValueError("the seed certificate has too few free supports")
    seed_mask = (1 << seed_width) - 1
    lifted_seed_supports = tuple(
      tuple(
        x for x in range(1 << args.width)
        if (x & seed_mask) in frozenset(support)
      )
      for support in raw_free_supports
    )
    seed_columns = binary_square_auxiliary_columns(
      args.width, lifted_seed_supports
    )
    seed_description = str(args.seed_supports_json)
  elif args.minimum_seed_distance or args.maximum_seed_distance is not None:
    raise ValueError("seed-distance bounds require --seed-supports-json")

  inherited_conflicts = ()
  if args.resume_conflicts is not None:
    previous = json.loads(args.resume_conflicts.read_text(encoding="utf-8"))
    inherited_conflicts = tuple(
      MultiBitRefinementConflict(
        tuple(
          (int(original), int(label))
          for original, label in conflict["choices"]
        ),
        tuple(int(row) for row in conflict["lower_rows"]),
      )
      for conflict in previous.get("conflicts", ())
    )

  trades = (
    ()
    if args.no_trade_constraints
    else octahedral_trade_hyperedges(table, 3 * args.width)
  )
  active_trades = tuple(
    edge for edge in trades
    if all(sum(column[row] for row in edge) % 2 == 0 for column in scaffold)
  )

  def report(event: str, details: dict[str, int | float]) -> None:
    print(json.dumps({"event": event, **details}), flush=True)

  result = synthesize_multibit_refinement_qubo(
    table,
    3 * args.width,
    scaffold,
    args.free_bits,
    seed_columns=seed_columns,
    minimum_seed_distance=args.minimum_seed_distance,
    maximum_seed_distance=args.maximum_seed_distance,
    optimize_seed_distance=args.optimize_seed_distance,
    initial_conflicts=inherited_conflicts,
    trade_hyperedges=trades,
    time_limit=args.time_limit,
    maximum_iterations=args.maximum_iterations,
    cut_batch_size=args.cut_batch_size,
    progress=report,
  )

  output_bits = 2 * args.width
  free_supports = tuple(
    tuple(
      index >> output_bits
      for index, value in enumerate(column)
      if value and table[index]
    )
    for column in result.refinement_columns
  )
  payload: dict[str, object] = {
    "relation": "unsigned-binary-square",
    "target_width": args.width,
    "scaffold_width": args.scaffold_width,
    "construction": "SAT-Farkas-multibit-refinement",
    "free_bits": args.free_bits,
    "seed": seed_description,
    "minimum_seed_distance": args.minimum_seed_distance,
    "maximum_seed_distance": args.maximum_seed_distance,
    "optimize_seed_distance": args.optimize_seed_distance,
    "lifted_supports": lifted_supports,
    "free_supports": free_supports,
    "inherited_conflicts": len(inherited_conflicts),
    "trade_hyperedges": len(trades),
    "active_trade_hyperedges": len(active_trades),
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
    payload["all_supports"] = lifted_supports + free_supports
    payload["coefficients"] = coefficients
    payload["metrics"] = {
      "semantic_variables": 3 * args.width,
      "auxiliary_variables": len(lifted_supports) + args.free_bits,
      "total_variables": (
        3 * args.width + len(lifted_supports) + args.free_bits
      ),
      "nonzero_coefficients": sum(value != 0 for value in coefficients),
      "maximum_absolute_coefficient": max(
        map(abs, coefficients), default=0
      ),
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
