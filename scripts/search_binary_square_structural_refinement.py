#!/usr/bin/env python3
"""Add one unrestricted bit to a fixed structural square scaffold."""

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
from sat_qubo.binary_square import binary_square_relation_table
from scripts.analyze_binary_square_schoolbook_collapse import (
  _structural_columns,
)


def _names(text: str) -> tuple[str, ...]:
  names = tuple(name.strip() for name in text.split(",") if name.strip())
  if not names:
    raise argparse.ArgumentTypeError("at least one name is required")
  return names


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--width", type=int, default=6)
  parser.add_argument("--scaffold", type=_names, required=True)
  parser.add_argument("--seed")
  parser.add_argument("--seed-radius", type=int)
  parser.add_argument("--time-limit", type=float, default=600)
  parser.add_argument("--maximum-iterations", type=int, default=100_000)
  parser.add_argument("--cut-batch-size", type=int, default=4096)
  parser.add_argument("--resume", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  table = binary_square_relation_table(args.width)
  bank = dict(_structural_columns(args.width, table))
  try:
    scaffold = tuple(bank[name] for name in args.scaffold)
  except KeyError as error:
    raise ValueError(
      f"unknown scaffold coordinate {error.args[0]!r}"
    ) from error
  seed = None
  if args.seed is not None:
    try:
      seed = bank[args.seed]
    except KeyError as error:
      raise ValueError(
        f"unknown seed coordinate {args.seed!r}"
      ) from error
  elif args.seed_radius is not None:
    raise ValueError("--seed-radius requires --seed")

  trades = octahedral_trade_hyperedges(table, 3 * args.width)
  active_trades = tuple(
    edge for edge in trades
    if all(
      sum(column[row] for row in edge) % 2 == 0
      for column in scaffold
    )
  )
  inherited_conflicts = ()
  if args.resume is not None:
    previous = json.loads(args.resume.read_text(encoding="utf-8"))
    if tuple(previous.get("scaffold", ())) != args.scaffold:
      raise ValueError("resume checkpoint uses a different scaffold")
    if (
        previous.get("seed") != args.seed
        or previous.get("seed_radius") != args.seed_radius
    ):
      raise ValueError("resume checkpoint uses a different seed search")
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
    initial_conflicts=inherited_conflicts,
    seed_column=seed,
    maximum_seed_distance=args.seed_radius,
    trade_hyperedges=trades,
    time_limit=args.time_limit,
    maximum_iterations=args.maximum_iterations,
    cut_batch_size=args.cut_batch_size,
    progress=report,
  )
  output_bits = 2 * args.width
  support = tuple(
    index >> output_bits
    for index, bit in enumerate(result.refinement_column)
    if bit and table[index]
  )
  scaffold_supports = tuple(
    tuple(
      index >> output_bits
      for index, bit in enumerate(column)
      if bit and table[index]
    )
    for column in scaffold
  )
  payload: dict[str, object] = {
    "relation": "unsigned-binary-square",
    "width": args.width,
    "construction": "fixed-structural-scaffold-plus-one-free-coordinate",
    "scaffold": args.scaffold,
    "scaffold_supports": scaffold_supports,
    "seed": args.seed,
    "seed_radius": args.seed_radius,
    "trade_hyperedges": len(trades),
    "active_trade_hyperedges": len(active_trades),
    "inherited_conflicts": len(inherited_conflicts),
    "status": result.status,
    "sat_iterations": result.sat_iterations,
    "coefficient_checks": result.coefficient_checks,
    "lower_rows": result.lower_rows,
    "seconds": result.elapsed,
    "message": result.message,
    "conflicts": [asdict(conflict) for conflict in result.conflicts],
  }
  if support:
    payload["refinement_support"] = support
  if result.encoding is not None and result.encoding.coefficients is not None:
    coefficients = result.encoding.coefficients
    payload["all_supports"] = (*scaffold_supports, support)
    payload["coefficients"] = coefficients
    payload["metrics"] = {
      "semantic_variables": 3 * args.width,
      "auxiliary_variables": len(scaffold) + 1,
      "total_variables": 3 * args.width + len(scaffold) + 1,
      "nonzero_coefficients": sum(value != 0 for value in coefficients),
      "maximum_absolute_coefficient": max(
        map(abs, coefficients), default=0
      ),
    }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )
  print(args.output)


if __name__ == "__main__":
  main()
