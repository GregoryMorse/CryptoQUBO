#!/usr/bin/env python3
"""Search for a small valid-row core proving a multiplication QUBO lower bound."""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import asdict
import glob
import json
from pathlib import Path
import random
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.multibit_refinement_cegar_qubo import (
  MultiBitRefinementConflict,
  synthesize_multibit_refinement_qubo,
)
from compiler.multiplication_qubo import make_rectangular_multiplication_relation
from compiler.trade_qubo import octahedral_trade_hyperedges


def multiplication_rows(first_bits: int, second_bits: int) -> tuple[int, ...]:
  output_bits = first_bits + second_bits
  return tuple(
    (first << (second_bits + output_bits))
    | (second << output_bits)
    | (first * second)
    for first in range(1 << first_bits)
    for second in range(1 << second_bits)
  )


def load_conflicts(patterns: tuple[str, ...]) -> tuple[MultiBitRefinementConflict, ...]:
  conflicts = []
  seen = set()
  for pattern in patterns:
    for raw_path in sorted(glob.glob(pattern)):
      payload = json.loads(Path(raw_path).read_text(encoding="utf-8"))
      raw_conflicts = payload.get("conflicts")
      if raw_conflicts is None and isinstance(payload.get("result"), dict):
        raw_conflicts = payload["result"].get("conflicts", ())
      for raw in raw_conflicts or ():
        choices = tuple(
          sorted((int(row), int(label)) for row, label in raw["choices"])
        )
        if choices in seen:
          continue
        seen.add(choices)
        conflicts.append(MultiBitRefinementConflict(
          choices,
          tuple(map(int, raw.get("lower_rows", ()))),
        ))
  return tuple(conflicts)


def select_core_rows(
  valid_rows: tuple[int, ...],
  conflicts: tuple[MultiBitRefinementConflict, ...],
  core_size: int,
  *,
  strategy: str = "closure",
  seed: int = 0,
) -> tuple[int, ...]:
  """Select rows which retain many *complete* exact conflict supports.

  Frequency-only selection can spend the row budget on fragments of many
  conflicts and retain none. ``closure`` instead adds complete supports by
  newly completed conflicts per added row. Seeded tie noise gives diversified
  cores while preserving the exact dual-derived ranking.
  """

  if not 1 <= core_size <= len(valid_rows):
    raise ValueError("core size is outside the valid-row range")
  valid = frozenset(valid_rows)
  supports = []
  score = defaultdict(float)
  for conflict in conflicts:
    support = frozenset(row for row, _label in conflict.choices)
    if not support or not support <= valid:
      continue
    supports.append(support)
    weight = 1.0 / len(support)
    for row in support:
      score[row] += weight
  if strategy not in {"closure", "frequency"}:
    raise ValueError("unknown core selection strategy")
  generator = random.Random(seed)
  tie_noise = {row: generator.random() for row in valid_rows}
  selected: set[int] = set()
  if strategy == "closure":
    available = tuple(support for support in supports if len(support) <= core_size)
    while len(selected) < core_size:
      best_row = None
      best_key = None
      for row in valid_rows:
        if row in selected:
          continue
        pressure = 0.0
        completed = 0
        for support in available:
          if row not in support:
            continue
          missing = len(support - selected)
          pressure += 1.0 / missing
          completed += missing == 1
        key = (
          completed,
          pressure,
          score[row],
          tie_noise[row],
        )
        if best_key is None or key > best_key:
          best_key = key
          best_row = row
      if best_row is None:
        break
      selected.add(best_row)
  ranked = sorted(
    valid_rows,
    key=lambda row: (-score[row], -tie_noise[row], row),
  )
  for row in ranked:
    if len(selected) >= core_size:
      break
    if row not in selected:
      selected.add(row)
  return tuple(sorted(selected))


def factor_pair_for_row(
  row: int, first_bits: int, second_bits: int
) -> tuple[int, int]:
  output_bits = first_bits + second_bits
  second = (row >> output_bits) & ((1 << second_bits) - 1)
  first = row >> (second_bits + output_bits)
  return first, second


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--first-bits", type=int, required=True)
  parser.add_argument("--second-bits", type=int, required=True)
  parser.add_argument("--free-bits", type=int, required=True)
  parser.add_argument("--core-size", type=int, required=True)
  parser.add_argument(
    "--core-strategy", choices=("closure", "frequency"), default="closure"
  )
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument(
    "--witness-row-source",
    type=Path,
    help="JSON containing an explicit witness_rows core",
  )
  parser.add_argument(
    "--initial-face",
    choices=("none", "first-high-zero", "second-high-zero"),
    default="none",
    help="use a canonical lower-width multiplication restriction as the core",
  )
  parser.add_argument(
    "--seed-kind",
    choices=("none", "three-by-four-perfect-hash"),
    default="none",
  )
  parser.add_argument(
    "--seed-certificate",
    type=Path,
    help="SAT core JSON whose exact auxiliary columns seed the next core",
  )
  parser.add_argument(
    "--omit", type=int, default=0,
    help="seven-bit coordinate omitted by the 3x4 perfect-hash seed",
  )
  parser.add_argument(
    "--optimize-seed-distance",
    action="store_true",
    help="enumerate labelings in minimum changed-row distance from the seed",
  )
  parser.add_argument("--minimum-seed-distance", type=int, default=0)
  parser.add_argument("--maximum-seed-distance", type=int)
  parser.add_argument("--conflict-source", action="append", default=[])
  parser.add_argument("--time-limit", type=float, default=600)
  parser.add_argument("--iterations", type=int, default=100000)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  input_count = 2 * (args.first_bits + args.second_bits)
  relation = make_rectangular_multiplication_relation(
    args.first_bits, args.second_bits
  )
  valid_rows = multiplication_rows(args.first_bits, args.second_bits)
  conflicts = load_conflicts(tuple(args.conflict_source))
  if args.witness_row_source is not None and args.initial_face != "none":
    parser.error("--witness-row-source and --initial-face are mutually exclusive")
  if args.witness_row_source is None and args.initial_face == "none":
    core_rows = select_core_rows(
      valid_rows,
      conflicts,
      args.core_size,
      strategy=args.core_strategy,
      seed=args.seed,
    )
  elif args.witness_row_source is not None:
    source = json.loads(args.witness_row_source.read_text(encoding="utf-8"))
    core_rows = tuple(sorted(map(int, source["witness_rows"])))
    if len(core_rows) != args.core_size or len(set(core_rows)) != len(core_rows):
      parser.error("explicit witness-row source does not match --core-size")
    if not set(core_rows) <= set(valid_rows):
      parser.error("explicit witness-row source contains a non-multiplication row")
  else:
    pairs = tuple(
      factor_pair_for_row(row, args.first_bits, args.second_bits)
      for row in valid_rows
    )
    if args.initial_face == "first-high-zero":
      limit = 1 << (args.first_bits - 1)
      core_rows = tuple(
        row for row, (first, _second) in zip(valid_rows, pairs)
        if first < limit
      )
    else:
      limit = 1 << (args.second_bits - 1)
      core_rows = tuple(
        row for row, (_first, second) in zip(valid_rows, pairs)
        if second < limit
      )
    if len(core_rows) != args.core_size:
      parser.error("selected restriction face does not match --core-size")
  core_set = frozenset(core_rows)
  inherited = tuple(
    conflict for conflict in conflicts
    if all(row in core_set for row, _label in conflict.choices)
  )
  trades = tuple(
    edge for edge in octahedral_trade_hyperedges(relation, input_count)
    if all(row in core_set for row in edge)
  )
  if args.seed_certificate is not None and args.seed_kind != "none":
    parser.error("--seed-certificate and --seed-kind are mutually exclusive")
  if (
    args.seed_certificate is None
    and (
      args.optimize_seed_distance
      or args.minimum_seed_distance
      or args.maximum_seed_distance is not None
    )
  ):
    parser.error("seed-distance controls require --seed-certificate")
  seeds = None
  if args.seed_kind == "three-by-four-perfect-hash":
    if (args.first_bits, args.second_bits, args.free_bits) != (3, 4, 6):
      parser.error("the 3x4 perfect-hash seed requires widths 3x4 and six bits")
    from scripts.search_mul3x4_six_aux_alternating import six_perfect_hash_seed
    seeds = six_perfect_hash_seed(args.omit, args.seed)
  elif args.seed_certificate is not None:
    seed_payload = json.loads(
      args.seed_certificate.read_text(encoding="utf-8")
    )
    seed_result = seed_payload.get("result", seed_payload)
    seed_encoding = seed_result.get("encoding")
    if seed_result.get("status") != "sat" or seed_encoding is None:
      parser.error("--seed-certificate must contain an exact SAT encoding")
    seeds = tuple(
      tuple(map(int, column))
      for column in seed_encoding["auxiliary_truth_columns"]
    )
    if len(seeds) != args.free_bits:
      parser.error("seed certificate has the wrong auxiliary width")
  result = synthesize_multibit_refinement_qubo(
    relation,
    input_count,
    (),
    args.free_bits,
    witness_rows=core_rows,
    seed_columns=seeds,
    minimum_seed_distance=args.minimum_seed_distance,
    maximum_seed_distance=args.maximum_seed_distance,
    optimize_seed_distance=args.optimize_seed_distance,
    initial_conflicts=inherited,
    break_coordinate_symmetry=True,
    trade_hyperedges=trades,
    time_limit=args.time_limit,
    maximum_iterations=args.iterations,
    cut_batch_size=8192,
    minimize_conflicts=True,
    progress=lambda event, data: print(
      json.dumps({"event": event, **data}), flush=True
    ),
  )
  unrestricted_label_space = (
    args.minimum_seed_distance == 0
    and args.maximum_seed_distance is None
  )
  proves_full_relation_lower_bound = (
    unrestricted_label_space
    and result.status in {"witness-subset-unsat", "scaffold-unsat"}
  )
  payload = {
    "format": "cryptoqubo.multiplication-core-cegar.v1",
    "first_bits": args.first_bits,
    "second_bits": args.second_bits,
    "free_bits": args.free_bits,
    "core_size": len(core_rows),
    "core_strategy": args.core_strategy,
    "seed": args.seed,
    "witness_row_source": (
      None if args.witness_row_source is None else str(args.witness_row_source)
    ),
    "initial_face": args.initial_face,
    "seed_kind": args.seed_kind,
    "seed_certificate": (
      None if args.seed_certificate is None else str(args.seed_certificate)
    ),
    "omitted_coordinate": args.omit,
    "optimize_seed_distance": args.optimize_seed_distance,
    "minimum_seed_distance": args.minimum_seed_distance,
    "maximum_seed_distance": args.maximum_seed_distance,
    "witness_rows": core_rows,
    "factor_pairs": tuple(
      factor_pair_for_row(row, args.first_bits, args.second_bits)
      for row in core_rows
    ),
    "source_conflicts": len(conflicts),
    "inherited_conflicts": len(inherited),
    "internal_trades": len(trades),
    "proves_full_relation_lower_bound": proves_full_relation_lower_bound,
    "claimed_lower_bound": (
      args.free_bits + 1
      if proves_full_relation_lower_bound
      else None
    ),
    "result": asdict(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "status": result.status,
    "message": result.message,
    "proves_full_relation_lower_bound": payload[
      "proves_full_relation_lower_bound"
    ],
  }), flush=True)


if __name__ == "__main__":
  main()
