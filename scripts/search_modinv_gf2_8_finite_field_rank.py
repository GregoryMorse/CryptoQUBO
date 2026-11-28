#!/usr/bin/env python3
"""Search direct ``modinv_gf2_8`` facets via GF(2) rank deficiency."""

from __future__ import annotations

import argparse
from dataclasses import asdict
from itertools import product
import json
from pathlib import Path

from compiler.finite_field_rank_qubo import (
  synthesize_gf2_rank_deficient_qubo,
)
from compiler.gf2_inversion_qubo import make_gf2_inversion_relation
from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo
from compiler.atom_qubo import qubo_features

from search_modinv_gf2_8_gaussian import _distributed_trade_seed


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--auxiliaries", type=int, default=6)
  parser.add_argument("--seed", type=int, default=1)
  parser.add_argument(
    "--seed-result",
    type=Path,
    help="reuse auxiliary truth columns from a previous result as the seed",
  )
  parser.add_argument("--time-limit", type=float, default=600)
  parser.add_argument("--maximum-iterations", type=int, default=100)
  parser.add_argument("--basis-clause-batch", type=int, default=2)
  parser.add_argument("--fixed-seed-rows", type=int, default=0)
  parser.add_argument(
    "--maximum-seed-bit-flips",
    type=int,
    help="restrict the witness coloring to a Hamming ball around the seed",
  )
  parser.add_argument(
    "--seed-mutable-coordinates",
    help="comma-separated auxiliary coordinates that may differ from the seed",
  )
  parser.add_argument(
    "--seed-coordinate-flip-limit",
    action="append",
    default=[],
    metavar="COORDINATE:LIMIT",
    help="bound changes to one seed coordinate; may be repeated",
  )
  parser.add_argument(
    "--expose-best",
    action="store_true",
    help="run full exposure on the highest deficient-rank coloring",
  )
  parser.add_argument(
    "--sat-solver", default="cryptominisat",
    choices=("cryptominisat", "cadical"),
  )
  parser.add_argument(
    "--allow-coordinate-factor-normals",
    action="store_true",
    help=(
      "allow GF(2) normals divisible by z_j or 1+z_j; by default these "
      "degenerate coordinate-hyperplane candidates are excluded"
    ),
  )
  parser.add_argument(
    "--minimum-mod2-quadratic-rank",
    type=int,
    choices=(0, 2, 4),
    default=4,
    help="reject low-rank modular quadratic parts (default: 4)",
  )
  parser.add_argument(
    "--require-gf3-singularity",
    action="store_true",
    help="require the witness matrix to be singular over GF(3) as well",
  )
  parser.add_argument(
    "--minimum-mod3-quadratic-rank",
    type=int,
    choices=(0, 2, 4),
    default=4,
    help="reject low-rank GF(3) quadratic normals (default: 4)",
  )
  parser.add_argument(
    "--forbid-gf3-nullspace-from",
    type=Path,
    action="append",
    default=[],
    help="compile sparse GF(3) nullspace vectors from a previous result",
  )
  parser.add_argument(
    "--forbidden-normal-source-slice",
    action="append",
    default=[],
    metavar="START:COUNT",
    help=(
      "take a deterministic slice of the sparse normals from the matching "
      "--forbid-gf3-nullspace-from source; may be repeated in source order"
    ),
  )
  parser.add_argument(
    "--maximum-forbidden-normal-support",
    type=int,
    default=4,
  )
  parser.add_argument(
    "--forbid-all-singleton-gf3-normals",
    action="store_true",
    help="require every lifted moment column to occur on some witness",
  )
  parser.add_argument(
    "--forbid-all-semantic-coordinate-aliases",
    action="store_true",
    help=(
      "bulk-exclude every identity x_i*z_j = x_k*z_j with 720 "
      "coefficient-free witness-coverage clauses"
    ),
  )
  parser.add_argument(
    "--maximum-forbidden-normal-count",
    type=int,
    help="retain only this many imported normals, shortest supports first",
  )
  parser.add_argument(
    "--swap-symmetric-labels",
    action="store_true",
    help="require equal auxiliary labels after swapping input and inverse",
  )
  parser.add_argument(
    "--force-label",
    action="append",
    default=[],
    metavar="ROW:COORDINATE:VALUE",
    help="fix one valid-row auxiliary label bit; may be repeated",
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  mutable_coordinates = None
  if args.seed_mutable_coordinates is not None:
    mutable_coordinates = tuple(
      int(value)
      for value in args.seed_mutable_coordinates.split(",")
      if value.strip()
    )
  coordinate_flip_limits = {}
  for specification in args.seed_coordinate_flip_limit:
    coordinate, limit = specification.split(":", 1)
    coordinate_flip_limits[int(coordinate)] = int(limit)
  fixed_auxiliary_labels = []
  for specification in args.force_label:
    row, coordinate, value = specification.split(":", 2)
    fixed_auxiliary_labels.append(
      (int(row), int(coordinate), int(value))
    )
  source_slices: list[tuple[int, int] | None] = []
  for specification in args.forbidden_normal_source_slice:
    if specification.lower() in {"all", "*"}:
      source_slices.append(None)
      continue
    start, count = specification.split(":", 1)
    parsed = (int(start), int(count))
    if parsed[0] < 0 or parsed[1] < 0:
      raise ValueError("forbidden-normal source slices must be nonnegative")
    source_slices.append(parsed)
  if len(source_slices) > len(args.forbid_gf3_nullspace_from):
    raise ValueError(
      "more source slices than --forbid-gf3-nullspace-from sources"
    )
  source_slices.extend(
    [None] * (len(args.forbid_gf3_nullspace_from) - len(source_slices))
  )

  relation = make_gf2_inversion_relation(8)
  table = tuple(
    relation(*semantic) for semantic in product((0, 1), repeat=16)
  )
  seed_source = f"distributed:{args.seed}"
  if args.seed_result is None:
    seed = _distributed_trade_seed(table, args.auxiliaries, args.seed)
  else:
    seed_payload = json.loads(args.seed_result.read_text())
    seed_columns = seed_payload.get("auxiliary_truth_columns", ())
    if len(seed_columns) != args.auxiliaries:
      raise ValueError("seed result has the wrong auxiliary width")
    if any(len(column) != len(table) for column in seed_columns):
      raise ValueError("seed result has a truth column of the wrong length")
    seed = tuple(
      sum(
        (int(seed_columns[coordinate][row]) & 1) << coordinate
        for coordinate in range(args.auxiliaries)
      )
      for row in range(len(table))
    )
    seed_source = str(args.seed_result)
  forbidden_gf3_normals = ()
  imported_normals = set()
  if args.forbid_all_singleton_gf3_normals:
    coefficient_count = len(qubo_features(
      (0,) * (16 + args.auxiliaries)
    ))
    for coefficient in range(coefficient_count):
      normal = [0] * coefficient_count
      normal[coefficient] = 1
      imported_normals.add(tuple(normal))
  imported_normal_source_counts = []
  for source_index, nullspace_source in enumerate(
      args.forbid_gf3_nullspace_from
  ):
    source_payload = json.loads(nullspace_source.read_text())
    source_columns = source_payload.get("auxiliary_truth_columns", ())
    if len(source_columns) != args.auxiliaries:
      raise ValueError("nullspace source has the wrong auxiliary width")
    true_rows = tuple(index for index, value in enumerate(table) if value)
    moment_rows = [
      [
        value % 3 for value in qubo_features(
          tuple((row >> (15 - index)) & 1 for index in range(16))
          + tuple(
            int(source_columns[coordinate][row])
            for coordinate in range(args.auxiliaries)
          )
        )
      ]
      for row in true_rows
    ]
    rank = 0
    pivots = []
    for column in range(len(moment_rows[0])):
      source = next(
        (
          row for row in range(rank, len(moment_rows))
          if moment_rows[row][column]
        ),
        None,
      )
      if source is None:
        continue
      moment_rows[rank], moment_rows[source] = (
        moment_rows[source], moment_rows[rank]
      )
      inverse = pow(moment_rows[rank][column], -1, 3)
      moment_rows[rank] = [
        inverse * value % 3 for value in moment_rows[rank]
      ]
      for row in range(len(moment_rows)):
        if row == rank or not moment_rows[row][column]:
          continue
        multiplier = moment_rows[row][column]
        moment_rows[row] = [
          (value - multiplier * pivot_value) % 3
          for value, pivot_value in zip(
            moment_rows[row], moment_rows[rank]
          )
        ]
      pivots.append(column)
      rank += 1
      if rank == len(moment_rows):
        break
    free_columns = [
      column for column in range(len(moment_rows[0]))
      if column not in pivots
    ]
    nullspace = []
    for free in free_columns:
      normal = [0] * len(moment_rows[0])
      normal[free] = 1
      for row, pivot in reversed(tuple(enumerate(pivots))):
        normal[pivot] = -sum(
          moment_rows[row][column] * normal[column]
          for column in range(pivot + 1, len(normal))
        ) % 3
      if sum(value != 0 for value in normal) <= (
          args.maximum_forbidden_normal_support
      ):
        nullspace.append(tuple(normal))
    nullspace.sort(
      key=lambda normal: (
        sum(value != 0 for value in normal),
        normal,
      )
    )
    source_slice = source_slices[source_index]
    if source_slice is not None:
      start, count = source_slice
      nullspace = nullspace[start:start + count]
    imported_normal_source_counts.append(len(nullspace))
    imported_normals.update(nullspace)
  ordered_imported_normals = sorted(
    imported_normals,
    key=lambda normal: (
      sum(value != 0 for value in normal),
      normal,
    ),
  )
  if args.maximum_forbidden_normal_count is not None:
    ordered_imported_normals = ordered_imported_normals[
      :args.maximum_forbidden_normal_count
    ]
  forbidden_gf3_normals = tuple(ordered_imported_normals)
  swap_pairs = ()
  normal_permutations = ()
  if args.swap_symmetric_labels:
    swap_pairs = tuple(
      (row, ((row & 0xff) << 8) | (row >> 8))
      for row, value in enumerate(table)
      if value and row < (((row & 0xff) << 8) | (row >> 8))
    )
    normal_permutations = (
      tuple(range(8, 16)) + tuple(range(0, 8))
      + tuple(range(16, 16 + args.auxiliaries)),
    )

  def progress(_event, data):
    print(json.dumps(data, sort_keys=True), flush=True)

  result = synthesize_gf2_rank_deficient_qubo(
    table,
    16,
    args.auxiliaries,
    seed_auxiliary_colors=seed,
    time_limit=args.time_limit,
    maximum_iterations=args.maximum_iterations,
    basis_clause_batch=args.basis_clause_batch,
    sat_solver=args.sat_solver,
    fixed_seed_rows=args.fixed_seed_rows,
    maximum_seed_bit_flips=args.maximum_seed_bit_flips,
    seed_mutable_coordinates=mutable_coordinates,
    seed_coordinate_flip_limits=coordinate_flip_limits,
    exclude_auxiliary_coordinate_factor_normals=(
      not args.allow_coordinate_factor_normals
    ),
    minimum_mod2_quadratic_rank=args.minimum_mod2_quadratic_rank,
    require_gf3_singularity=args.require_gf3_singularity,
    minimum_mod3_quadratic_rank=(
      args.minimum_mod3_quadratic_rank
      if args.require_gf3_singularity else 0
    ),
    forbidden_gf3_normals=forbidden_gf3_normals,
    forbid_semantic_coordinate_aliases=(
      args.forbid_all_semantic_coordinate_aliases
    ),
    fixed_auxiliary_labels=fixed_auxiliary_labels,
    equal_label_rows=swap_pairs,
    normal_coordinate_permutations=normal_permutations,
    progress=progress,
  )
  payload = asdict(result)
  if (
      args.expose_best
      and result.status == "unknown"
      and result.auxiliary_truth_columns
  ):
    exposure = synthesize_fixed_witness_qubo(
      table,
      16,
      result.auxiliary_truth_columns,
      time_limit=args.time_limit,
      maximum_iterations=1000,
      cut_batch_size=512,
    )
    payload["best_exposure"] = asdict(exposure)
    if exposure.status == "sat":
      payload["status"] = "sat"
      payload["message"] = (
        "finite-field coloring passed exact global exposure"
      )
  payload.update({
    "relation": "modinv_gf2_8",
    "field": 2,
    "distributed_seed": args.seed,
    "seed_source": seed_source,
    "fixed_seed_rows": args.fixed_seed_rows,
    "maximum_seed_bit_flips": args.maximum_seed_bit_flips,
    "seed_mutable_coordinates": mutable_coordinates,
    "seed_coordinate_flip_limits": coordinate_flip_limits,
    "excluded_auxiliary_coordinate_factor_normals": (
      not args.allow_coordinate_factor_normals
    ),
    "minimum_mod2_quadratic_rank": args.minimum_mod2_quadratic_rank,
    "required_gf3_singularity": args.require_gf3_singularity,
    "minimum_mod3_quadratic_rank": (
      args.minimum_mod3_quadratic_rank
      if args.require_gf3_singularity else 0
    ),
    "forbidden_gf3_normal_count": len(forbidden_gf3_normals),
    "forbidden_gf3_normal_supports": [
      sum(value != 0 for value in normal)
      for normal in forbidden_gf3_normals
    ],
    "forbidden_normal_source_slices": source_slices,
    "imported_normal_source_counts": imported_normal_source_counts,
    "forbid_semantic_coordinate_aliases": (
      args.forbid_all_semantic_coordinate_aliases
    ),
    "fixed_auxiliary_labels": fixed_auxiliary_labels,
    "swap_symmetric_labels": args.swap_symmetric_labels,
  })
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n")
  print(json.dumps({
    key: payload[key] for key in (
      "status", "iterations", "rational_rank", "full_rank_clauses",
      "low_rank_clauses", "sign_clauses", "sat_variables", "sat_clauses",
      "elapsed", "message",
    )
  }, sort_keys=True))
  print(args.output)


if __name__ == "__main__":
  main()
