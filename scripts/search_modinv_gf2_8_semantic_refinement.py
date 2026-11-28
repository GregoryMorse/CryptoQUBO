#!/usr/bin/env python3
"""Search an unrestricted semantic phase bit over a five-bit inverse scaffold."""

from __future__ import annotations

import argparse
from dataclasses import asdict
from itertools import product
import json
from pathlib import Path

from compiler.gf2_inversion_qubo import (
  make_gf2_inversion_relation,
  modinv_gf2_8_quadratic_trade_auxiliary,
  modinv_gf2_8_tower_trace,
)
from compiler.refinement_cegar_qubo import (
  OneBitRefinementConflict,
  synthesize_one_bit_refinement_qubo,
)
from compiler.trade_qubo import octahedral_trade_hyperedges


_SIGNAL_NAMES = tuple(
  f"{group}{index}"
  for group in ("product", "inverse_input", "inverse_output")
  for index in range(4)
)
_SEED_NAMES = _SIGNAL_NAMES + ("quadratic_trade_anf",)


def _parse_signals(value: str) -> tuple[str, ...]:
  result = tuple(item.strip() for item in value.split(",") if item.strip())
  unknown = set(result) - set(_SIGNAL_NAMES)
  if unknown:
    raise argparse.ArgumentTypeError(f"unknown tower signals: {sorted(unknown)}")
  if not result or len(result) > 12 or len(set(result)) != len(result):
    raise argparse.ArgumentTypeError(
      "the scaffold must contain one through twelve distinct signals"
    )
  return result


def _candidate_columns() -> dict[str, tuple[int, ...]]:
  values = {name: [] for name in _SIGNAL_NAMES}
  for semantic in product((0, 1), repeat=16):
    trace = sum(modinv_gf2_8_tower_trace(semantic[:8]), ())
    for name, bit in zip(_SIGNAL_NAMES, trace):
      values[name].append(bit)
  result = {name: tuple(column) for name, column in values.items()}
  result["quadratic_trade_anf"] = tuple(
    modinv_gf2_8_quadratic_trade_auxiliary(semantic)
    for semantic in product((0, 1), repeat=16)
  )
  return result


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument(
    "--scaffold",
    type=_parse_signals,
    default=(
      "product0", "product1", "product2",
      "inverse_output0", "inverse_output1",
    ),
  )
  parser.add_argument(
    "--seed", choices=_SEED_NAMES, default="quadratic_trade_anf"
  )
  parser.add_argument("--time-limit", type=float, default=600)
  parser.add_argument("--maximum-iterations", type=int, default=100_000)
  parser.add_argument("--resume-conflicts", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  relation = make_gf2_inversion_relation(8)
  table = tuple(
    relation(*semantic) for semantic in product((0, 1), repeat=16)
  )
  columns = _candidate_columns()
  inherited = ()
  if args.resume_conflicts is not None:
    previous = json.loads(args.resume_conflicts.read_text())
    inherited = tuple(
      OneBitRefinementConflict(
        tuple(tuple(choice) for choice in conflict["choices"]),
        tuple(conflict["lower_rows"]),
      )
      for conflict in previous["conflicts"]
    )
  edges = octahedral_trade_hyperedges(table, 16)

  def progress(_event, data):
    conflicts = int(data["conflicts"])
    if conflicts <= 10 or conflicts % 100 == 0:
      print(json.dumps(data, sort_keys=True), flush=True)

  result = synthesize_one_bit_refinement_qubo(
    table,
    16,
    tuple(columns[name] for name in args.scaffold),
    initial_conflicts=inherited,
    seed_column=columns[args.seed],
    trade_hyperedges=edges,
    time_limit=args.time_limit,
    maximum_iterations=args.maximum_iterations,
    cut_batch_size=512,
    progress=progress,
  )
  payload = asdict(result)
  payload.update({
    "relation": "modinv_gf2_8",
    "auxiliaries": len(args.scaffold) + 1,
    "scaffold": args.scaffold,
    "seed": args.seed,
    "octahedral_trades": len(edges),
    "inherited_conflicts": len(inherited),
  })
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n")
  print(json.dumps({
    key: payload[key] for key in (
      "status", "sat_iterations", "coefficient_checks",
      "lower_rows", "elapsed", "message",
    )
  }, sort_keys=True))
  print(args.output)


if __name__ == "__main__":
  main()
