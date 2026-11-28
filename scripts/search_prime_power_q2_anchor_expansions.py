#!/usr/bin/env python3
"""Search one-coordinate aux-free max-|Q|=2 expansions of catalog leaves.

This is a deliberately small pragmatic lane for n=25 and n=27.  It expands
each side of the current five-bit production radix by one nonzero residue,
uses the exact projected coefficient LP to rank semantic representatives,
and checks many resulting transversals with an exact integer separator.
Only exhaustively verified formulas are emitted.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import random
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_p23_compact_maxq2_radices import (
  guided_representatives,
  make_features,
  projected_lp_energy,
  solve_fixed_forest,
)
from scripts.scan_modular_basis_pair_catalog import relation_rows, verify


def production_anchor(modulus: int):
  payload = json.loads(
    (ROOT / "sat_qubo" / "data" / "qubo_mod_n_eq_k.json").read_text()
  )
  matches = [
    row for row in payload["entries"]
    if int(row.get("modulus", -1)) == modulus
    and row.get("relation") == "fixed_product"
    and int(row.get("target", -1)) == 1
  ]
  if not matches:
    raise ValueError(f"no production anchor for n={modulus}, k=1")
  row = min(matches, key=lambda item: len(item["left_basis"]) + len(item["right_basis"]))
  return tuple(row["left_basis"]), tuple(row["right_basis"])


def expansions(modulus: int, side: str):
  left, right = production_anchor(modulus)
  rows = []
  sides = ("right",) if side == "right" else (("left", "right") if side == "both" else ("left",))
  seen = set()
  for expanded_side in sides:
    for weight in range(1, modulus):
      candidate = (
        tuple(sorted((*left, weight))) if expanded_side == "left" else left,
        tuple(sorted((*right, weight))) if expanded_side == "right" else right,
      )
      if candidate in seen:
        continue
      seen.add(candidate)
      rows.append((expanded_side, weight, *candidate))
  return rows


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int, choices=(25, 27))
  parser.add_argument("--side", choices=("left", "right", "both"), default="both")
  parser.add_argument("--trials", type=int, default=1024)
  parser.add_argument("--guide-timeout", type=float, default=10.0)
  parser.add_argument("--forest-timeout", type=float, default=0.2)
  parser.add_argument("--wall-time", type=float, default=1200.0)
  parser.add_argument("--seed", type=int, default=20260812)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--output-dir", type=Path)
  args = parser.parse_args()
  if args.output_dir is None:
    args.output_dir = ROOT / "research_results" / "maxq2_tournament" / f"n{args.modulus}_q2_anchor_expand"
  args.output_dir.mkdir(parents=True, exist_ok=True)
  checkpoint = args.output_dir / f"shard_{args.shard_index}.jsonl"
  existing = set()
  if checkpoint.exists():
    existing = {
      (row["expanded_side"], int(row["added_weight"]))
      for row in map(json.loads, checkpoint.read_text().splitlines()) if row
    }

  all_rows = expansions(args.modulus, args.side)
  chosen = [
    row for index, row in enumerate(all_rows)
    if index % args.shard_count == args.shard_index
    and (row[0], row[1]) not in existing
  ]
  max_width = max(len(left) + len(right) for _, _, left, right in all_rows)
  bits, features = make_features(max_width)
  import gurobipy as gp
  env = gp.Env(empty=True)
  env.setParam("OutputFlag", 0)
  env.setParam("Threads", 1)
  env.start()
  started = time.monotonic()
  found = None
  counts = Counter()
  try:
    with checkpoint.open("a", encoding="utf-8") as handle:
      for pair_index, (expanded_side, weight, left, right) in enumerate(chosen):
        if time.monotonic() - started >= args.wall_time:
          break
        valid, groups = relation_rows(
          args.modulus, left, right, "product", 1, bits
        )
        guide_status, energies, guide_seconds = projected_lp_energy(
          env, features, valid, groups,
          coefficient_bound=2,
          timeout=min(args.guide_timeout, max(.01, args.wall_time - (time.monotonic() - started))),
          seed=args.seed + weight + pair_index * 101,
        )
        forest_counts = Counter()
        coefficients = None
        trials_done = 0
        if guide_status == "survivor":
          for trial in range(args.trials):
            if time.monotonic() - started >= args.wall_time:
              break
            representatives = guided_representatives(
              features, groups, energies, trial,
              args.seed + weight * 1009 + pair_index * 9176, 2,
            )
            status, candidate, _seconds = solve_fixed_forest(
              env, features, valid, representatives,
              coefficient_bound=2,
              timeout=args.forest_timeout,
              seed=args.seed + weight * 65537 + trial,
            )
            trials_done += 1
            forest_counts[status] += 1
            if status == "sat":
              coefficients = candidate
              break
        verified = bool(
          coefficients is not None and verify(features, valid, groups, coefficients)
        )
        status = "sat" if verified else f"guide_{guide_status}_no_sat"
        record = {
          "modulus": args.modulus,
          "target": 1,
          "expanded_side": expanded_side,
          "added_weight": weight,
          "left_basis": left,
          "right_basis": right,
          "total_variables": len(left) + len(right),
          "auxiliary_variables": 0,
          "coefficient_bound": 2,
          "status": status,
          "verified": verified,
          "coefficients": coefficients if verified else None,
          "guide_seconds": guide_seconds,
          "trials": trials_done,
          "forest_status_counts": dict(forest_counts),
        }
        handle.write(json.dumps(record, separators=(",", ":")) + "\n")
        handle.flush()
        counts[status] += 1
        if verified:
          found = record
          break
  finally:
    env.dispose()
  summary = {
    "format": "cryptoqubo.prime-power-q2-anchor-expansion.v1",
    "status": "sat" if found else "bounded-search-no-sat",
    "modulus": args.modulus,
    "coefficient_bound": 2,
    "processed_this_run": sum(counts.values()),
    "status_counts": dict(counts),
    "elapsed_seconds": time.monotonic() - started,
    "certificate": found,
    "sampled_transversals_do_not_prove_unsat": True,
  }
  (args.output_dir / f"summary_shard_{args.shard_index}.json").write_text(
    json.dumps(summary, indent=2) + "\n", encoding="utf-8"
  )
  print(json.dumps(summary, indent=2))


if __name__ == "__main__":
  main()
