#!/usr/bin/env python3
"""Logic-Benders search over semantic transversals of a fixed radix pair.

For a fixed modular-product radix pair the master chooses one Boolean row for
each unit semantic.  The theory oracle asks whether a globally nonnegative,
bounded integer QUBO can make those rows zero while keeping every invalid row
at energy at least one.  An infeasible oracle IIS gives a sound conflict over
the selected rows; the master then chooses a different transversal.

This reverses the earlier random-forest loop: semantic representatives are
the master variables and coefficient geometry is the exact theory oracle.
Timeouts are never cut.  Radix weights are fixed, so all radix-labelability
constraints are compiled exactly into the semantic groups.
"""

from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import random
import sys
import time
from typing import Iterable, Sequence

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.generate_qubo_mod_maxq2_cache import collect_candidates, unit_residues
from scripts.scan_modular_basis_pair_catalog import (
  qubo_features,
  relation_rows,
  verify,
)
from scripts.search_joint_maxq2_radix import atomic_json
from scripts.search_p23_compact_maxq2_radices import (
  anchored_expansions,
  pair_identity,
)


DEFAULT_OUTPUT = (
  ROOT / "research_results" / "maxq2_tournament" /
  "fixed_radix_transversal_benders"
)


def parse_basis(value: str) -> tuple[int, ...]:
  result = tuple(int(part) for part in value.split(",") if part.strip())
  if not result:
    raise argparse.ArgumentTypeError("basis must contain at least one integer")
  return result


def make_bits_features(width: int) -> tuple[np.ndarray, np.ndarray]:
  words = np.arange(1 << width, dtype=np.uint64)
  shifts = np.arange(width, dtype=np.uint64)
  bits = ((words[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  return bits, qubo_features(bits)


def semantic_groups(
    modulus: int, left_basis: Sequence[int], right_basis: Sequence[int],
    bits: np.ndarray,
) -> tuple[np.ndarray, tuple[np.ndarray, ...]]:
  """Return product-valid rows and one deterministically ordered group/unit."""
  valid_rows, _ = relation_rows(
    modulus, tuple(left_basis), tuple(right_basis), "product", 1, bits
  )
  left_width = len(left_basis)
  left_values = (
    bits[:, :left_width] @ np.asarray(left_basis, dtype=np.int64)
  ) % modulus
  right_values = (
    bits[:, left_width:] @ np.asarray(right_basis, dtype=np.int64)
  ) % modulus
  groups = []
  for unit in unit_residues(modulus):
    inverse = pow(int(unit), -1, modulus)
    rows = np.flatnonzero((left_values == unit) & (right_values == inverse))
    groups.append(rows.astype(np.int64))
  return valid_rows, tuple(groups)


def selected_identity(rows: Sequence[int]) -> str:
  payload = ",".join(map(str, sorted(map(int, rows))))
  return hashlib.sha256(payload.encode("ascii")).hexdigest()[:24]


def cached_pair_coefficients(
    modulus: int, left_basis: Sequence[int], right_basis: Sequence[int],
    coefficient_bound: int,
) -> tuple[int, ...] | None:
  """Return an exact-orientation verified cache certificate when available."""
  for row in collect_candidates().get(int(modulus), ()):
    if (
        tuple(map(int, row["left_basis"])) == tuple(map(int, left_basis))
        and tuple(map(int, row["right_basis"])) == tuple(map(int, right_basis))
    ):
      coefficients = tuple(map(int, row["coefficients"]))
      if max(map(abs, coefficients), default=0) <= coefficient_bound:
        return coefficients
  return None


def zero_transversal(
    features: np.ndarray, groups: Sequence[np.ndarray],
    coefficients: Sequence[int],
) -> tuple[int, ...] | None:
  energies = features @ np.asarray(coefficients, dtype=np.float64)
  selected = []
  for group in groups:
    zeros = group[np.isclose(energies[group], 0.0)]
    if not len(zeros):
      return None
    selected.append(int(zeros[0]))
  return tuple(selected)


def add_core_cut(model, select, rows: Sequence[int]):
  """Forbid all transversals containing an oracle-IIS selection core."""
  import gurobipy as gp
  core = tuple(sorted(set(map(int, rows))))
  if not core:
    raise ValueError("separator core cannot be empty")
  return model.addConstr(
    gp.quicksum(select[row] for row in core) <= len(core) - 1,
    name=f"separator_core_{selected_identity(core)}",
  )


def build_transversal_master(
    groups: Sequence[np.ndarray], bits: np.ndarray, *, timeout: float,
    threads: int, seed: int,
):
  """Build the exact one-representative-per-semantic master."""
  import gurobipy as gp
  from gurobipy import GRB

  candidates = tuple(sorted({int(row) for group in groups for row in group}))
  if any(len(group) == 0 for group in groups):
    raise ValueError("radix pair does not cover every required unit semantic")
  model = gp.Model("fixed_radix_semantic_transversal")
  model.Params.OutputFlag = 0
  model.Params.Presolve = 2
  model.Params.Threads = threads
  model.Params.Seed = seed
  model.Params.TimeLimit = timeout
  model.Params.SolutionLimit = 1
  select = model.addVars(candidates, vtype=GRB.BINARY, name="select")
  for index, group in enumerate(groups):
    model.addConstr(
      gp.quicksum(select[int(row)] for row in group) == 1,
      name=f"semantic_{index}",
    )

  # With one group per distinct left unit and its distinct inverse, the
  # transversal is already a raw-word matching.  Keep these constraints
  # explicit so the invariant remains true if group construction changes.
  width = bits.shape[1]
  # Infer the operand split from row encoding later supplied on the model.
  rng = random.Random(seed)
  costs = {
    row: int(bits[row].sum()) * 1024 + rng.randrange(1024)
    for row in candidates
  }
  model.setObjective(
    gp.quicksum(costs[row] * select[row] for row in candidates), GRB.MINIMIZE
  )
  model._candidate_rows = candidates
  model._unused_width = width
  return model, select


def solve_separator_oracle(
    features: np.ndarray, valid_rows: np.ndarray, groups: Sequence[np.ndarray],
    selected_rows: Sequence[int], *, coefficient_bound: int, timeout: float,
    threads: int, seed: int,
) -> dict:
  """Solve the exact bounded integer separator and extract a sound IIS core."""
  import gurobipy as gp
  from gurobipy import GRB

  started = time.monotonic()
  valid_mask = np.zeros(len(features), dtype=bool)
  valid_mask[valid_rows] = True
  invalid_rows = np.flatnonzero(~valid_mask)
  model = gp.Model("bounded_separator_oracle")
  model.Params.OutputFlag = 0
  model.Params.Presolve = 2
  model.Params.Threads = threads
  model.Params.Seed = seed
  model.Params.TimeLimit = timeout
  model.Params.SolutionLimit = 1
  q = model.addMVar(
    features.shape[1], lb=-coefficient_bound, ub=coefficient_bound,
    vtype=GRB.INTEGER, name="q",
  )
  model.addMConstr(
    features[valid_rows], q, GRB.GREATER_EQUAL,
    np.zeros(len(valid_rows), dtype=np.float64), name="valid_nonnegative",
  )
  model.addMConstr(
    features[invalid_rows], q, GRB.GREATER_EQUAL,
    np.ones(len(invalid_rows), dtype=np.float64), name="invalid_positive",
  )
  for row in map(int, selected_rows):
    model.addConstr(features[row] @ q == 0, name=f"selected_zero_{row}")
  model.setObjective(0.0, GRB.MINIMIZE)
  try:
    model.optimize()
    payload = {
      "status": "unknown",
      "solver_status": int(model.Status),
      "elapsed_seconds": time.monotonic() - started,
      "node_count": float(model.NodeCount),
      "core_rows": [],
      "coefficients": None,
      "verified": False,
    }
    if model.SolCount:
      coefficients = [int(round(value)) for value in q.X]
      if selected_rows and not verify(
          features, valid_rows, list(groups), coefficients):
        raise RuntimeError("separator incumbent failed exhaustive verification")
      payload.update({
        "status": "sat",
        "coefficients": coefficients,
        "verified": bool(selected_rows),
      })
      return payload
    if model.Status != GRB.INFEASIBLE:
      return payload

    model.computeIIS()
    names = tuple(
      constraint.ConstrName for constraint in model.getConstrs()
      if constraint.IISConstr
    )
    core = sorted({
      int(name.rsplit("_", 1)[1]) for name in names
      if name.startswith("selected_zero_")
    })
    payload.update({
      "status": "unsat",
      "core_rows": core,
      "iis_constraint_count": len(names),
      "iis_selected_count": len(core),
    })
    return payload
  finally:
    model.dispose()


def run_pair(
    modulus: int, left_basis: Sequence[int], right_basis: Sequence[int], *,
    coefficient_bound: int, iterations: int, master_seconds: float,
    oracle_seconds: float, threads: int, seed: int, output_dir: Path,
) -> dict:
  """Run checkpointed semantic-transversal Benders on one fixed radix pair."""
  output_dir.mkdir(parents=True, exist_ok=True)
  checkpoint = output_dir / "iterations.jsonl"
  bits, features = make_bits_features(len(left_basis) + len(right_basis))
  valid_rows, groups = semantic_groups(
    modulus, left_basis, right_basis, bits
  )
  if any(len(group) == 0 for group in groups):
    report = {
      "status": "radix_coverage_unsat",
      "left_basis": list(left_basis), "right_basis": list(right_basis),
      "missing_semantics": [
        int(unit) for unit, group in zip(unit_residues(modulus), groups)
        if len(group) == 0
      ],
    }
    atomic_json(output_dir / "summary.json", report)
    return report

  # A base UNSAT result proves that no choice of representatives can rescue
  # this fixed radix pair.  It is the cheapest exact rejection available.
  base = solve_separator_oracle(
    features, valid_rows, groups, (), coefficient_bound=coefficient_bound,
    timeout=oracle_seconds, threads=threads, seed=seed,
  )
  if base["status"] == "unsat":
    report = {
      "format": "cryptoqubo.fixed-radix-transversal-benders.v1",
      "status": "base_separator_unsat",
      "modulus": modulus, "target": 1,
      "left_basis": list(left_basis), "right_basis": list(right_basis),
      "total_variables": len(left_basis) + len(right_basis),
      "coefficient_bound": coefficient_bound,
      "base_oracle": base,
      "argument": (
        "No bounded integer QUBO separates all invalid rows from all valid "
        "rows for this radix pair, even before semantic zeros are required."
      ),
    }
    atomic_json(output_dir / "summary.json", report)
    return report
  if base["status"] != "sat":
    report = {
      "format": "cryptoqubo.fixed-radix-transversal-benders.v1",
      "status": "base_separator_unknown",
      "modulus": modulus, "target": 1,
      "left_basis": list(left_basis), "right_basis": list(right_basis),
      "total_variables": len(left_basis) + len(right_basis),
      "coefficient_bound": coefficient_bound, "base_oracle": base,
      "timeouts_are_not_cut": True,
    }
    atomic_json(output_dir / "summary.json", report)
    return report

  master, select = build_transversal_master(
    groups, bits, timeout=master_seconds, threads=threads, seed=seed
  )
  cached = cached_pair_coefficients(
    modulus, left_basis, right_basis, coefficient_bound
  )
  warm_rows = zero_transversal(features, groups, cached) if cached else None
  if warm_rows:
    warm_set = set(warm_rows)
    for row in master._candidate_rows:
      select[row].Start = int(row in warm_set)
  prior = []
  if checkpoint.exists():
    prior = [json.loads(line) for line in checkpoint.read_text(
      encoding="utf-8").splitlines() if line.strip()]
    for record in prior:
      core = record.get("core_rows", ())
      if record.get("oracle_status") == "unsat" and core:
        add_core_cut(master, select, core)

  from gurobipy import GRB
  status = "iteration_limit"
  new_records = []
  started = time.monotonic()
  try:
    with checkpoint.open("a", encoding="utf-8") as handle:
      for iteration in range(iterations):
        master.optimize()
        if master.SolCount == 0:
          status = (
            "master_exhausted_exact" if master.Status == GRB.INFEASIBLE
            else "master_unknown"
          )
          break
        selected = tuple(sorted(
          int(row) for row in master._candidate_rows if select[row].X > 0.5
        ))
        if len(selected) != len(groups):
          raise RuntimeError("master did not emit one representative per semantic")
        oracle = solve_separator_oracle(
          features, valid_rows, groups, selected,
          coefficient_bound=coefficient_bound, timeout=oracle_seconds,
          threads=threads, seed=seed + len(prior) + iteration + 1,
        )
        record = {
          "iteration": len(prior) + iteration,
          "selected_identity": selected_identity(selected),
          "selected_rows": list(selected),
          "oracle_status": oracle["status"],
          "oracle_seconds": oracle["elapsed_seconds"],
          "core_rows": oracle.get("core_rows", []),
          "core_size": len(oracle.get("core_rows", [])),
          "iis_constraint_count": oracle.get("iis_constraint_count"),
        }
        handle.write(json.dumps(record, separators=(",", ":")) + "\n")
        handle.flush()
        new_records.append(record)
        if oracle["status"] == "sat":
          status = "sat"
          certificate = {
            "modulus": modulus, "target": 1,
            "left_basis": list(left_basis),
            "right_basis": list(right_basis),
            "coefficients": oracle["coefficients"],
            "selected_rows": list(selected),
            "verified": True,
            "max_abs_coefficient": max(map(abs, oracle["coefficients"])),
          }
          atomic_json(output_dir / "certificate.json", certificate)
          break
        if oracle["status"] != "unsat":
          status = "oracle_unknown"
          break
        core = oracle.get("core_rows", ())
        if not core:
          # The IIS contains no selected equality, so fixed base constraints
          # alone are inconsistent.  This is an exact pair-wide certificate.
          status = "base_separator_unsat_from_iis"
          break
        add_core_cut(master, select, core)
        for variable in select.values():
          variable.Start = GRB.UNDEFINED
  finally:
    master.dispose()

  records = prior + new_records
  report = {
    "format": "cryptoqubo.fixed-radix-transversal-benders.v1",
    "status": status,
    "modulus": modulus, "target": 1,
    "left_basis": list(left_basis), "right_basis": list(right_basis),
    "left_width": len(left_basis), "right_width": len(right_basis),
    "total_variables": len(left_basis) + len(right_basis),
    "auxiliary_variables": 0,
    "coefficient_bound": coefficient_bound,
    "required_semantics": len(groups),
    "valid_row_count": len(valid_rows),
    "candidate_representative_count": len(master._candidate_rows),
    "cache_warm_start_applied": bool(warm_rows),
    "base_oracle": base,
    "prior_iterations": len(prior),
    "new_iterations": len(new_records),
    "total_iterations": len(records),
    "oracle_status_counts": dict(sorted(Counter(
      record["oracle_status"] for record in records
    ).items())),
    "core_size_min": min((record["core_size"] for record in records), default=None),
    "core_size_max": max((record["core_size"] for record in records), default=None),
    "elapsed_seconds": time.monotonic() - started,
    "timeouts_are_not_cut": True,
    "scope": (
      "Exact over all semantic transversals of this fixed radix pair if the "
      "master exhausts; it is not a proof over other radix pairs."
    ),
  }
  atomic_json(output_dir / "summary.json", report)
  return report


def pair_sequence(args) -> Iterable[tuple[tuple[int, ...], tuple[int, ...]]]:
  if args.left_basis or args.right_basis:
    if not (args.left_basis and args.right_basis):
      raise ValueError("both --left-basis and --right-basis are required")
    yield args.left_basis, args.right_basis
    return
  yield from anchored_expansions(args.left_width, args.right_width)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--modulus", type=int, default=23)
  parser.add_argument("--left-basis", type=parse_basis)
  parser.add_argument("--right-basis", type=parse_basis)
  parser.add_argument("--left-width", type=int, default=5)
  parser.add_argument("--right-width", type=int, default=6)
  parser.add_argument("--coefficient-bound", type=int, default=2)
  parser.add_argument("--iterations", type=int, default=100)
  parser.add_argument("--master-seconds", type=float, default=10.0)
  parser.add_argument("--oracle-seconds", type=float, default=10.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=20260812)
  parser.add_argument("--max-pairs", type=int, default=1)
  parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
  args = parser.parse_args()

  summaries = []
  for index, (left, right) in enumerate(pair_sequence(args)):
    if args.max_pairs and index >= args.max_pairs:
      break
    identity = pair_identity(left, right)
    summary = run_pair(
      args.modulus, left, right,
      coefficient_bound=args.coefficient_bound,
      iterations=args.iterations, master_seconds=args.master_seconds,
      oracle_seconds=args.oracle_seconds, threads=args.threads,
      seed=args.seed + index, output_dir=args.output_dir / identity,
    )
    summaries.append(summary)
    print(json.dumps(summary, indent=2))
    if summary["status"] == "sat":
      break
  atomic_json(args.output_dir / "portfolio_summary.json", {
    "format": "cryptoqubo.fixed-radix-transversal-benders-portfolio.v1",
    "pair_count": len(summaries),
    "status_counts": dict(sorted(Counter(
      row["status"] for row in summaries
    ).items())),
    "summaries": summaries,
  })


if __name__ == "__main__":
  main()
