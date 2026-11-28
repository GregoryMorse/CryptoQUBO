#!/usr/bin/env python3
"""Exact fixed-radix separator search using small representative IIS cuts."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.analyze_fixed_forest_iis import extract_conflict
from scripts.scan_modular_basis_pair_catalog import relation_rows, verify
from scripts.search_p23_compact_maxq2_radices import (
  MODULUS,
  anchored_expansions,
  make_features,
  production_anchor,
  solve_fixed_forest,
)


DEFAULT_OUTPUT = (
  ROOT / "research_results" / "maxq2_tournament" / "fixed_forest_iis" /
  "p23_fixed_radix_benders.json"
)


def parse_basis(text: str) -> tuple[int, ...]:
  values = tuple(int(value) for value in text.split(",") if value)
  if not values:
    raise argparse.ArgumentTypeError("basis must contain at least one weight")
  return values


def selected_rows(groups, variables) -> tuple[int, ...]:
  return tuple(
    int(max(group, key=lambda row: variables[int(row)].X))
    for group in groups
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "--expanded-index", type=int, default=-1,
    help="-1 uses the 5x5 production radix; otherwise a 5x6 anchor expansion",
  )
  parser.add_argument("--left-basis", type=parse_basis)
  parser.add_argument("--right-basis", type=parse_basis)
  parser.add_argument(
    "--decoder-census", type=Path,
    help="weighted-transducer result JSON containing the requested record",
  )
  parser.add_argument("--record-index", type=int)
  parser.add_argument("--modulus", type=int, default=MODULUS)
  parser.add_argument(
    "--decoder-width", type=int,
    help="instantiate a source transducer motif at this target width",
  )
  parser.add_argument("--coefficient-bound", type=int, default=2)
  parser.add_argument("--wall-time", type=float, default=600.0)
  parser.add_argument("--subproblem-timeout", type=float, default=30.0)
  parser.add_argument("--max-iterations", type=int, default=100000)
  parser.add_argument(
    "--no-shrink-cores", action="store_true",
    help="use the sound raw IIS core directly, avoiding repeated LP resolves",
  )
  parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
  args = parser.parse_args()

  decoder_record = None
  invalid_rows = None
  if args.decoder_census is not None:
    from scripts.search_weighted_transducer_leaf import (
      relation_from_tables,
      verify_shared_leaf,
    )
    from scripts.test_transducer_motif_transfer import instantiate_decoder
    if args.record_index is None:
      parser.error("--decoder-census requires --record-index")
    census = json.loads(args.decoder_census.read_text(encoding="utf-8"))
    decoder_record = next(
      record for record in census["records"]
      if int(record["pair_index"]) == args.record_index
    )
    if args.decoder_width is None:
      left_table = tuple(map(int, decoder_record["left_decoder"]["table"]))
      right_table = tuple(map(int, decoder_record["right_decoder"]["table"]))
    else:
      left_table = instantiate_decoder(
        decoder_record["left_decoder"], args.modulus, args.decoder_width
      )
      right_table = instantiate_decoder(
        decoder_record["right_decoder"], args.modulus, args.decoder_width
      )
    left = right = ()
    radix_label = f"decoder_record_{args.record_index}"
  elif args.left_basis or args.right_basis:
    if not (args.left_basis and args.right_basis):
      parser.error("--left-basis and --right-basis must be supplied together")
    left, right = args.left_basis, args.right_basis
    radix_label = "explicit"
  elif args.expanded_index < 0:
    if args.modulus != MODULUS:
      parser.error("non-p23 runs require explicit bases or a decoder census")
    left, right = production_anchor()
    radix_label = "production_5x5"
  else:
    expansions = anchored_expansions(5, 6)
    left, right = expansions[args.expanded_index]
    radix_label = f"anchor_expansion_{args.expanded_index}_5x6"

  if decoder_record is not None:
    width = (len(left_table) - 1).bit_length()
    bits, features = make_features(2 * width)
    invalid_rows, groups = relation_from_tables(
      args.modulus, left_table, right_table
    )
    valid_mask = np.ones(len(features), dtype=bool)
    valid_mask[invalid_rows] = False
    valid = np.flatnonzero(valid_mask)
  else:
    verify_shared_leaf = None
    bits, features = make_features(len(left) + len(right))
    valid, groups = relation_rows(
      args.modulus, left, right, "product", 1, bits,
    )

  import gurobipy as gp
  from gurobipy import GRB

  env = gp.Env(empty=True)
  env.setParam("OutputFlag", 0)
  env.setParam("Threads", 1)
  env.start()
  master = gp.Model(env=env)
  master.Params.OutputFlag = 0
  master.Params.Threads = 1
  master.Params.Presolve = 2
  master.Params.Seed = 20260812
  all_rows = sorted({int(row) for group in groups for row in group})
  choose = master.addVars(all_rows, vtype=GRB.BINARY, name="choose")
  for index, group in enumerate(groups):
    master.addConstr(
      gp.quicksum(choose[int(row)] for row in group) == 1,
      name=f"one_representative_{index}",
    )
  # A deterministic non-flat objective avoids repeatedly relying on arbitrary
  # simplex tie-breaking after each learned clause.
  master.setObjective(
    gp.quicksum(((row * 2654435761) & 0xffff) * choose[row]
                for row in all_rows),
    GRB.MINIMIZE,
  )

  started = time.monotonic()
  cut_sizes = []
  lp_cuts = 0
  integer_cuts = 0
  status = "unknown"
  coefficients = None
  iteration = 0
  try:
    for iteration in range(1, args.max_iterations + 1):
      if time.monotonic() - started >= args.wall_time:
        status = "wall_time"
        break
      master.optimize()
      if master.Status == GRB.INFEASIBLE:
        status = "unsat"
        break
      if not master.SolCount:
        status = "master_unknown"
        break
      forest = selected_rows(groups, choose)
      conflict = extract_conflict(
        env, features, valid, forest,
        coefficient_bound=args.coefficient_bound,
        integer=False, timeout=args.subproblem_timeout,
        shrink=not args.no_shrink_cores,
      )
      if conflict.status == "infeasible":
        core = conflict.shrunk_core_rows
        lp_cuts += 1
      elif conflict.status == "feasible":
        conflict = extract_conflict(
          env, features, valid, forest,
          coefficient_bound=args.coefficient_bound,
          integer=True, timeout=args.subproblem_timeout,
          shrink=not args.no_shrink_cores,
        )
        if conflict.status == "infeasible":
          core = conflict.shrunk_core_rows
          integer_cuts += 1
        elif conflict.status == "feasible":
          trial_status, coefficients, _ = solve_fixed_forest(
            env, features, valid, forest,
            coefficient_bound=args.coefficient_bound,
            timeout=args.subproblem_timeout, seed=20260812 + iteration,
          )
          certificate_ok = (
            verify_shared_leaf(features, invalid_rows, groups, coefficients)
            if decoder_record is not None
            else verify(features, valid, groups, coefficients)
          )
          if trial_status != "sat" or not certificate_ok:
            raise RuntimeError("feasible forest failed exact certificate check")
          status = "sat"
          break
        else:
          status = f"integer_{conflict.status}"
          break
      else:
        status = f"lp_{conflict.status}"
        break

      if not core:
        # The permanent energy constraints alone are infeasible.
        status = "unsat_permanent_constraints"
        break
      master.addConstr(
        gp.quicksum(choose[row] for row in core) <= len(core) - 1,
        name=f"core_cut_{iteration}",
      )
      cut_sizes.append(len(core))
      if iteration <= 10 or iteration % 25 == 0:
        print(
          f"iteration={iteration} core={len(core)} "
          f"range={min(cut_sizes)}..{max(cut_sizes)}", flush=True,
        )
  finally:
    master.dispose()
    env.dispose()

  payload = {
    "status": status,
    "modulus": args.modulus,
    "target": 1,
    "radix_label": radix_label,
    "left_basis": list(left),
    "right_basis": list(right),
    "decoder_record_index": args.record_index,
    "left_decoder": (
      decoder_record["left_decoder"] if decoder_record is not None else None
    ),
    "right_decoder": (
      decoder_record["right_decoder"] if decoder_record is not None else None
    ),
    "coefficient_bound": args.coefficient_bound,
    "iterations": iteration,
    "lp_core_cuts": lp_cuts,
    "integer_core_cuts": integer_cuts,
    "minimum_core_size": min(cut_sizes) if cut_sizes else None,
    "maximum_core_size": max(cut_sizes) if cut_sizes else None,
    "mean_core_size": sum(cut_sizes) / len(cut_sizes) if cut_sizes else None,
    "elapsed_seconds": time.monotonic() - started,
    "coefficients": coefficients,
    "verified": coefficients is not None,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
