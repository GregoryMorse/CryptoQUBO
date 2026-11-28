#!/usr/bin/env python3
"""Measure reusable IIS cuts for fixed-representative modular QUBO forests.

For a fixed radix pair the separator's global constraints are permanent:
every semantically valid row has nonnegative energy and every invalid row has
energy at least one.  A forest adds one equality ``E(row) == 0`` per nonzero
residue.  If a subset C of those equalities is already infeasible, the master
may soundly learn

    sum(select[row] for row in C) <= len(C) - 1.

This diagnostic extracts a Gurobi IIS, then greedily makes its representative
part irreducible while retaining *all* permanent constraints.  It tries the LP
first (a Farkas-strength conflict that is also valid for integer Q); only when
the LP is feasible does it repeat with bounded-integer coefficients.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
import json
import math
from pathlib import Path
import random
import sys
import time
from typing import Sequence

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.scan_modular_basis_pair_catalog import relation_rows
from scripts.search_p23_compact_maxq2_radices import (
  MODULUS,
  anchored_expansions,
  forest_representatives,
  make_features,
  production_anchor,
  production_anchor_zero_rows,
)


DEFAULT_OUTPUT = (
  ROOT / "research_results" / "maxq2_tournament" /
  "fixed_forest_iis" / "p23_q2_core_census.json"
)


@dataclass(frozen=True)
class Conflict:
  coefficient_domain: str
  status: str
  forest_size: int
  iis_core_rows: tuple[int, ...]
  shrunk_core_rows: tuple[int, ...]
  solve_seconds: float
  shrink_seconds: float

  @property
  def cut_size(self) -> int:
    return len(self.shrunk_core_rows)


def logic_cut(core_rows: Sequence[int]) -> tuple[tuple[int, ...], int]:
  """Return canonical rows and RHS for sum(x[row]) <= RHS."""
  rows = tuple(sorted(set(map(int, core_rows))))
  if not rows:
    raise ValueError("a representative conflict cut cannot be empty")
  return rows, len(rows) - 1


def cut_coverage(
    groups: Sequence[np.ndarray], core_rows: Sequence[int],
) -> dict[str, int | float]:
  """Count forests rejected by a core in the one-row-per-group master."""
  row_group_size = {
    int(row): len(group) for group in groups for row in group
  }
  core = tuple(map(int, core_rows))
  denominator = math.prod(row_group_size[row] for row in core)
  total = math.prod(len(group) for group in groups)
  eliminated = total // denominator
  return {
    "total_forests": total,
    "forests_eliminated": eliminated,
    "fraction_eliminated": 1.0 / denominator,
    "log10_total_forests": math.log10(total) if total else 0.0,
    "log10_forests_eliminated": math.log10(eliminated) if eliminated else 0.0,
    # A whole-forest no-good removes exactly one forest.
    "log10_improvement_over_whole_forest_cut": (
      math.log10(eliminated) if eliminated else 0.0
    ),
  }


def _build_model(
    env, features: np.ndarray, valid_rows: np.ndarray,
    representatives: Sequence[int], *, coefficient_bound: int,
    integer: bool, timeout: float,
):
  import gurobipy as gp
  from gurobipy import GRB

  valid_mask = np.zeros(len(features), dtype=bool)
  valid_mask[np.asarray(valid_rows, dtype=np.int64)] = True
  invalid_rows = np.flatnonzero(~valid_mask)
  model = gp.Model(env=env)
  model.Params.OutputFlag = 0
  model.Params.Threads = 1
  model.Params.Presolve = 2
  model.Params.NumericFocus = 3
  model.Params.FeasibilityTol = 1e-9
  model.Params.DualReductions = 0
  model.Params.InfUnbdInfo = 1
  model.Params.TimeLimit = timeout
  q = model.addMVar(
    features.shape[1], lb=-coefficient_bound, ub=coefficient_bound,
    vtype=GRB.INTEGER if integer else GRB.CONTINUOUS, name="q",
  )
  model.addMConstr(
    features[valid_rows], q, GRB.GREATER_EQUAL,
    np.zeros(len(valid_rows), dtype=np.float64), name="valid",
  )
  model.addMConstr(
    features[invalid_rows], q, GRB.GREATER_EQUAL,
    np.ones(len(invalid_rows), dtype=np.float64), name="invalid",
  )
  handles = {}
  for row in sorted(set(map(int, representatives))):
    handles[row] = model.addConstr(
      features[row] @ q == 0.0, name=f"representative_zero_{row}",
    )
  model.setObjective(0.0, GRB.MINIMIZE)
  model.update()
  return model, handles


def _status(model) -> str:
  from gurobipy import GRB
  if model.SolCount:
    return "feasible"
  if model.Status == GRB.INFEASIBLE:
    return "infeasible"
  if model.Status == GRB.TIME_LIMIT:
    return "timeout"
  return f"gurobi_{model.Status}"


def extract_conflict(
    env, features: np.ndarray, valid_rows: np.ndarray,
    representatives: Sequence[int], *, coefficient_bound: int = 2,
    integer: bool = False, timeout: float = 30.0, shrink: bool = True,
) -> Conflict:
  """Extract and greedily shrink a representative-only infeasibility core."""
  from gurobipy import GRB

  started = time.monotonic()
  model, handles = _build_model(
    env, features, valid_rows, representatives,
    coefficient_bound=coefficient_bound, integer=integer, timeout=timeout,
  )
  try:
    model.optimize()
    status = _status(model)
    solve_seconds = time.monotonic() - started
    if status != "infeasible":
      return Conflict(
        "integer" if integer else "continuous", status,
        len(handles), (), (), solve_seconds, 0.0,
      )

    model.computeIIS()
    iis_rows = tuple(sorted(
      row for row, constraint in handles.items() if constraint.IISConstr
    ))
    if not shrink:
      return Conflict(
        "integer" if integer else "continuous", "infeasible", len(handles),
        iis_rows, iis_rows, solve_seconds, 0.0,
      )

    # Constraints absent from the IIS can be relaxed immediately.  Equality
    # to zero is deactivated by turning it into the already-present E >= 0.
    active = set(iis_rows)
    for row, constraint in handles.items():
      if row not in active:
        constraint.Sense = GRB.GREATER_EQUAL
        constraint.RHS = 0.0
    model.update()
    model.optimize()
    if _status(model) != "infeasible":
      raise RuntimeError("IIS representative projection did not stay infeasible")

    shrink_started = time.monotonic()
    for row in tuple(sorted(active)):
      constraint = handles[row]
      constraint.Sense = GRB.GREATER_EQUAL
      constraint.RHS = 0.0
      model.update()
      model.optimize()
      trial_status = _status(model)
      if trial_status == "infeasible":
        active.remove(row)
      else:
        # Unknown is not a proof that the smaller set is infeasible.
        constraint.Sense = GRB.EQUAL
        constraint.RHS = 0.0
        model.update()
    return Conflict(
      "integer" if integer else "continuous", "infeasible", len(handles),
      iis_rows, tuple(sorted(active)), solve_seconds,
      time.monotonic() - shrink_started,
    )
  finally:
    model.dispose()


def bits(width: int) -> np.ndarray:
  words = np.arange(1 << width, dtype=np.uint64)
  shifts = np.arange(width, dtype=np.uint64)
  return ((words[:, None] >> shifts[None, :]) & 1).astype(np.int8)


def sample_forests(
    *, pairs: int, forests_per_pair: int, seed: int,
) -> list[tuple[tuple[int, ...], tuple[int, ...], tuple[int, ...], str]]:
  result = []
  left_bits, right_bits = bits(5), bits(6)
  anchor_left, anchor_right = production_anchor()
  result.append((
    anchor_left, anchor_right,
    production_anchor_zero_rows(5, 5), "production_anchor_q4_zeros",
  ))
  for pair_index, (left, right) in enumerate(anchored_expansions(5, 6)[:pairs]):
    rng = random.Random(seed + pair_index * 100003)
    for trial in range(forests_per_pair):
      representatives = forest_representatives(
        left, right, left_bits, right_bits, rng, trial,
      )
      result.append((left, right, representatives, f"pair{pair_index}_trial{trial}"))
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--pairs", type=int, default=6)
  parser.add_argument("--forests-per-pair", type=int, default=3)
  parser.add_argument("--coefficient-bound", type=int, default=2)
  parser.add_argument("--timeout", type=float, default=30.0)
  parser.add_argument("--seed", type=int, default=20260812)
  parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
  args = parser.parse_args()

  import gurobipy as gp
  env = gp.Env(empty=True)
  env.setParam("OutputFlag", 0)
  env.setParam("Threads", 1)
  env.start()
  records = []
  try:
    for left, right, representatives, label in sample_forests(
        pairs=args.pairs, forests_per_pair=args.forests_per_pair,
        seed=args.seed):
      width = len(left) + len(right)
      all_bits, features = make_features(width)
      valid, groups = relation_rows(
        MODULUS, left, right, "product", 1, all_bits,
      )
      lp = extract_conflict(
        env, features, valid, representatives,
        coefficient_bound=args.coefficient_bound, integer=False,
        timeout=args.timeout,
      )
      integer = None
      if lp.status == "feasible":
        integer = extract_conflict(
          env, features, valid, representatives,
          coefficient_bound=args.coefficient_bound, integer=True,
          timeout=args.timeout,
        )
      chosen = integer if integer is not None else lp
      coverage = (
        cut_coverage(groups, chosen.shrunk_core_rows)
        if chosen.status == "infeasible" and chosen.shrunk_core_rows else None
      )
      records.append({
        "label": label,
        "left_basis": list(left),
        "right_basis": list(right),
        "lp": asdict(lp) | {"cut_size": lp.cut_size},
        "integer": (
          asdict(integer) | {"cut_size": integer.cut_size}
          if integer is not None else None
        ),
        "cut_coverage": coverage,
      })
      print(
        f"{label}: {chosen.coefficient_domain} {chosen.status}; "
        f"forest={chosen.forest_size}, IIS={len(chosen.iis_core_rows)}, "
        f"shrunk={chosen.cut_size}", flush=True,
      )
  finally:
    env.dispose()

  cut_sizes = [
    (row["integer"] or row["lp"])["cut_size"] for row in records
    if (row["integer"] or row["lp"])["status"] == "infeasible"
  ]
  payload = {
    "modulus": MODULUS,
    "coefficient_bound": args.coefficient_bound,
    "records": records,
    "summary": {
      "forest_count": len(records),
      "resolved_infeasible": len(cut_sizes),
      "minimum_cut_size": min(cut_sizes) if cut_sizes else None,
      "maximum_cut_size": max(cut_sizes) if cut_sizes else None,
      "mean_cut_size": (
        sum(cut_sizes) / len(cut_sizes) if cut_sizes else None
      ),
      "mean_log10_forests_eliminated": (
        sum(row["cut_coverage"]["log10_forests_eliminated"]
            for row in records if row["cut_coverage"] is not None)
        / len(cut_sizes) if cut_sizes else None
      ),
      "whole_forest_size": 22,
    },
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(payload["summary"], indent=2))


if __name__ == "__main__":
  main()
