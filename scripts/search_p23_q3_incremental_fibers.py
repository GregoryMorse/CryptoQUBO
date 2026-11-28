#!/usr/bin/env python3
"""Find a compact aux-free p=23 max-|Q|=3 leaf by fiber generation.

The usual exact model introduces a representative selector for every valid
raw row at once.  This version starts with only the coefficient polytope and
adds selector disjunctions *only* for semantic fibers that are missing a
zero.  A linear objective minimizing total valid energy is retained between
rounds; in practice it supplies many semantic zeros before their disjunction
is explicitly installed.

The initial candidate family is the complete set of inequivalent one-weight
expansions of the verified 5+5 p=23 production leaf.  Optional random
expansions follow it.  Every emitted certificate is exhaustively verified.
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
  MODULUS,
  candidates,
  make_features,
)
from scripts.scan_modular_basis_pair_catalog import relation_rows, verify


DEFAULT_OUTPUT = (
  ROOT / "research_results" / "maxq2_tournament" / "p23_q3_incremental"
)


def solve_incremental(
    env,
    features: np.ndarray,
    valid_rows: np.ndarray,
    groups: list[np.ndarray],
    *,
    timeout: float,
    seed: int,
    coefficient_bound: int = 3,
) -> tuple[str, list[int] | None, dict]:
  """Solve the exact existential-fiber model by constraint generation."""
  import gurobipy as gp
  from gurobipy import GRB

  started = time.monotonic()
  deadline = started + timeout
  valid_mask = np.zeros(len(features), dtype=bool)
  valid_mask[valid_rows] = True
  invalid_rows = np.flatnonzero(~valid_mask)
  model = gp.Model(env=env)
  model.Params.OutputFlag = 0
  model.Params.Presolve = 2
  model.Params.Threads = 1
  model.Params.Seed = seed
  model.Params.MIPFocus = 1
  model.Params.IntegralityFocus = 1
  model.Params.Symmetry = 2
  q = model.addMVar(
    features.shape[1], lb=-coefficient_bound, ub=coefficient_bound,
    vtype=GRB.INTEGER, name="q",
  )
  model.addMConstr(
    features[valid_rows], q, GRB.GREATER_EQUAL,
    np.zeros(len(valid_rows), dtype=np.float64),
  )
  model.addMConstr(
    features[invalid_rows], q, GRB.GREATER_EQUAL,
    np.ones(len(invalid_rows), dtype=np.float64),
  )
  # The all-zero word is invalid, so its energy is the constant coefficient.
  # A smaller constant is both annealer-friendly and a strong decomposition.
  model.addConstr(q[-1] >= 1)
  model.setObjective(features[valid_rows].sum(axis=0) @ q, GRB.MINIMIZE)

  installed: set[int] = set()
  selector_count = 0
  rounds = 0
  best_missing = len(groups)
  best_coefficients = None
  try:
    while True:
      remaining = deadline - time.monotonic()
      if remaining <= 0:
        return "timeout", best_coefficients, {
          "rounds": rounds,
          "installed_fibers": len(installed),
          "selectors": selector_count,
          "best_missing_fibers": best_missing,
          "seconds": time.monotonic() - started,
        }
      model.Params.TimeLimit = remaining
      model.optimize()
      if model.Status == GRB.INFEASIBLE:
        return "unsat", None, {
          "rounds": rounds,
          "installed_fibers": len(installed),
          "selectors": selector_count,
          "best_missing_fibers": best_missing,
          "seconds": time.monotonic() - started,
        }
      if not model.SolCount:
        return "timeout", best_coefficients, {
          "rounds": rounds,
          "installed_fibers": len(installed),
          "selectors": selector_count,
          "best_missing_fibers": best_missing,
          "seconds": time.monotonic() - started,
        }

      candidate = [int(round(value)) for value in q.X]
      energies = features @ np.asarray(candidate, dtype=np.float64)
      missing = [
        index for index, group in enumerate(groups)
        if float(np.min(energies[group])) != 0.0
      ]
      if len(missing) < best_missing:
        best_missing = len(missing)
        best_coefficients = candidate
      if not missing:
        if not verify(features, valid_rows, groups, candidate):
          raise RuntimeError("incremental SAT certificate failed verification")
        return "sat", candidate, {
          "rounds": rounds,
          "installed_fibers": len(installed),
          "selectors": selector_count,
          "best_missing_fibers": 0,
          "seconds": time.monotonic() - started,
        }

      # Install several worst missing fibers per round.  The group-specific
      # selector block is exact: nonnegative integral energy plus E<=M(1-z)
      # and sum(z)>=1 is equivalent to at least one zero in the fiber.
      missing.sort(
        key=lambda index: float(np.min(energies[groups[index]])), reverse=True
      )
      added = 0
      for group_index in missing:
        if group_index in installed:
          continue
        group = groups[group_index]
        selectors = model.addMVar(
          len(group), vtype=GRB.BINARY,
          name=f"fiber_{group_index}_zero",
        )
        bounds = (
          np.count_nonzero(features[group], axis=1) * coefficient_bound
        ).astype(np.float64)
        model.addConstr(features[group] @ q + bounds * selectors <= bounds)
        model.addConstr(selectors.sum() >= 1)
        installed.add(group_index)
        selector_count += len(group)
        added += 1
        if added >= 4:
          break
      if not added:
        # All missing fibers were already exact constraints.  This can only
        # be a numerical inconsistency; force a clean reoptimization once.
        model.Params.NumericFocus = 3
      q.Start = np.asarray(candidate, dtype=np.float64)
      rounds += 1
  finally:
    model.dispose()


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--left-width", type=int, default=5)
  parser.add_argument("--right-width", type=int, default=6)
  parser.add_argument("--pair-timeout", type=float, default=120.0)
  parser.add_argument("--wall-time", type=float, default=1200.0)
  parser.add_argument("--max-pairs", type=int, default=0)
  parser.add_argument("--seed", type=int, default=20260812)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
  args = parser.parse_args()
  args.output_dir.mkdir(parents=True, exist_ok=True)
  checkpoint = args.output_dir / "results.jsonl"
  existing: dict[str, dict] = {}
  if checkpoint.exists():
    for line in checkpoint.read_text(encoding="utf-8").splitlines():
      if line.strip():
        row = json.loads(line)
        existing[row["identity"]] = row

  bits, features = make_features(args.left_width + args.right_width)
  import gurobipy as gp
  env = gp.Env(empty=True)
  env.setParam("OutputFlag", 0)
  env.setParam("Threads", 1)
  env.start()
  started = time.monotonic()
  processed = 0
  found = None
  try:
    with checkpoint.open("a", encoding="utf-8") as handle:
      for row in candidates(
          args.left_width, args.right_width, args.seed,
          args.shard_count, args.shard_index):
        if row["identity"] in existing:
          continue
        if args.max_pairs and processed >= args.max_pairs:
          break
        if args.wall_time and time.monotonic() - started >= args.wall_time:
          break
        left = tuple(map(int, row["left_basis"]))
        right = tuple(map(int, row["right_basis"]))
        valid, groups = relation_rows(
          MODULUS, left, right, "product", 1, bits
        )
        status, coefficients, metadata = solve_incremental(
          env, features, valid, groups,
          timeout=min(
            args.pair_timeout,
            max(0.01, args.wall_time - (time.monotonic() - started)),
          ),
          seed=args.seed + int(row["generation_index"]),
        )
        verified = bool(
          status == "sat"
          and coefficients is not None
          and verify(features, valid, groups, coefficients)
        )
        record = {
          **row,
          "status": status,
          "coefficients": coefficients if verified else None,
          "verified": verified,
          "semantic_fibers": len(groups),
          **metadata,
        }
        handle.write(json.dumps(record, separators=(",", ":")) + "\n")
        handle.flush()
        existing[row["identity"]] = record
        processed += 1
        if verified:
          found = record
          break
  finally:
    env.dispose()

  counts = Counter(row["status"] for row in existing.values())
  summary = {
    "format": "cryptoqubo.p23-q3-incremental-fibers.v1",
    "status": "sat" if found else "bounded-search-no-sat",
    "modulus": MODULUS,
    "target": 1,
    "left_width": args.left_width,
    "right_width": args.right_width,
    "total_variables": args.left_width + args.right_width,
    "auxiliary_variables": 0,
    "coefficient_bound": 3,
    "processed_total": len(existing),
    "processed_this_run": processed,
    "status_counts": dict(sorted(counts.items())),
    "elapsed_seconds": time.monotonic() - started,
    "certificate": found,
    "timeouts_are_unknown": True,
  }
  temporary = args.output_dir / "summary.json.tmp"
  temporary.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output_dir / "summary.json")
  print(json.dumps(summary, indent=2))


if __name__ == "__main__":
  main()
