#!/usr/bin/env python3
"""Logic-Benders search for aux-free max-|Q|<=2 modular inverse leaves.

The master chooses an integral, globally nonnegative QUBO and its *exact*
Boolean zero support.  The subproblem fixes that support and searches only
for radix weights labeling every zero as a unit inverse and covering every
unit semantic.  At a fixed support size K, an infeasible labeling produces
the exact logic cut ``sum(z[row] for row in Z) <= K-1``.  This removes the
entire zero-set geometry Z, including every coefficient vector realizing it.

No subproblem timeout is cut: unknown remains unknown.  Every SAT leaf is
exhaustively verified by the repository verifier before being written.
"""

from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import random
import sys
import time
from typing import Mapping, Sequence

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.generate_qubo_mod_maxq2_cache import collect_candidates
from scripts.search_joint_maxq2_radix import (
  atomic_json,
  qubo_feature_row,
  unit_residues,
)
from scripts.search_maxq2_template_radix_labels import (
  coefficient_count,
  energy_support,
  solve_template,
)


DEFAULT_OUTPUT = (
  ROOT / "research_results" / "maxq2_tournament" / "logic_benders"
)


def feature_matrix(width: int) -> np.ndarray:
  return np.asarray([
    qubo_feature_row(tuple((word >> bit) & 1 for bit in range(width)))
    for word in range(1 << width)
  ], dtype=np.int16)


def zero_support_identity(rows: Sequence[int]) -> str:
  payload = ",".join(map(str, sorted(map(int, rows))))
  return hashlib.sha256(payload.encode("ascii")).hexdigest()[:24]


def cached_warm_start(
    modulus: int, left_width: int, right_width: int,
) -> tuple[int, ...] | None:
  for row in collect_candidates().get(int(modulus), ()):
    if (
        len(row["left_basis"]) == left_width
        and len(row["right_basis"]) == right_width
        and row.get("auxiliary_bits", row.get("auxiliary_variables", 0)) == 0
    ):
      coefficients = tuple(map(int, row["coefficients"]))
      if max(map(abs, coefficients), default=0) <= 2:
        return coefficients
  return None


def add_support_cut(model, zero_vars, zero_rows: Sequence[int], support_size: int):
  """Exclude one exact support when every master support has fixed size K."""
  import gurobipy as gp
  rows = tuple(sorted(map(int, zero_rows)))
  if len(rows) != support_size:
    raise ValueError("support cut size differs from fixed master support size")
  return model.addConstr(
    gp.quicksum(zero_vars[row] for row in rows) <= support_size - 1,
    name=f"label_nogood_{zero_support_identity(rows)}",
  )


def add_monotone_core_cut(model, zero_vars, core_rows: Sequence[int]):
  """Forbid every future support containing an IIS-proven edge core."""
  import gurobipy as gp
  rows = tuple(sorted(set(map(int, core_rows))))
  if not rows:
    raise ValueError("monotone conflict core cannot be empty")
  identity = zero_support_identity(rows)
  return model.addConstr(
    gp.quicksum(zero_vars[row] for row in rows) <= len(rows) - 1,
    name=f"label_core_{identity}",
  )


def build_master(
    left_width: int, right_width: int, support_size: int, constant: int,
    *, seed: int, time_limit: float, threads: int, symmetry_breaking: bool = True,
    zero_support_matching: bool = False,
    semantic_component_slack: int | None = None,
):
  import gurobipy as gp
  from gurobipy import GRB

  width = left_width + right_width
  features = feature_matrix(width)
  model = gp.Model("maxq2_zero_geometry_master")
  model.Params.OutputFlag = 0
  model.Params.Presolve = 2
  model.Params.MIPFocus = 1
  model.Params.IntegralityFocus = 1
  model.Params.Symmetry = 2
  model.Params.Seed = seed
  model.Params.Threads = threads
  model.Params.TimeLimit = time_limit
  model.Params.SolutionLimit = 1

  q = model.addVars(
    coefficient_count(width), lb=-2, ub=2, vtype=GRB.INTEGER, name="q"
  )
  zero = model.addVars(1 << width, vtype=GRB.BINARY, name="zero")
  model.addConstr(q[coefficient_count(width) - 1] == constant, name="constant")
  model.addConstr(
    gp.quicksum(zero[row] for row in range(1 << width)) == support_size,
    name="fixed_zero_support_size",
  )

  # The all-zero word on either operand decodes to residue zero independently
  # of the radix weights.  Such a raw pair can never represent a unit inverse.
  # These are universal labelability cuts, not heuristic symmetry breaking.
  left_mask = (1 << left_width) - 1
  for row in range(1 << width):
    left_word = row & left_mask
    right_word = row >> left_width
    if left_word == 0 or right_word == 0:
      model.addConstr(zero[row] == 0, name=f"nonunit_zero_word_{row}")

  if zero_support_matching:
    # With exactly phi(p) zeros, coverage is bijective: two zeros sharing a
    # raw word would decode to the same semantic and leave another uncovered.
    for left_word in range(1, 1 << left_width):
      model.addConstr(
        gp.quicksum(
          zero[left_word + (right_word << left_width)]
          for right_word in range(1, 1 << right_width)
        ) <= 1,
        name=f"left_matching_{left_word}",
      )
    for right_word in range(1, 1 << right_width):
      model.addConstr(
        gp.quicksum(
          zero[left_word + (right_word << left_width)]
          for left_word in range(1, 1 << left_width)
        ) <= 1,
        name=f"right_matching_{right_word}",
      )
  else:
    # If two zero edges share one endpoint, the other endpoints must decode to
    # the same residue.  Hamming-neighbor words differ by exactly one nonzero
    # radix weight, so equality is impossible.  Add the resulting universal
    # pairwise conflicts without assuming a perfect matching.
    for left_word in range(1, 1 << left_width):
      for right_word in range(1, 1 << right_width):
        for bit in range(right_width):
          neighbor = right_word ^ (1 << bit)
          if neighbor <= right_word or neighbor == 0:
            continue
          model.addConstr(
            zero[left_word + (right_word << left_width)]
            + zero[left_word + (neighbor << left_width)] <= 1,
            name=f"right_hamming1_{left_word}_{right_word}_{neighbor}",
          )
    for right_word in range(1, 1 << right_width):
      for left_word in range(1, 1 << left_width):
        for bit in range(left_width):
          neighbor = left_word ^ (1 << bit)
          if neighbor <= left_word or neighbor == 0:
            continue
          model.addConstr(
            zero[left_word + (right_word << left_width)]
            + zero[neighbor + (right_word << left_width)] <= 1,
            name=f"left_hamming1_{right_word}_{left_word}_{neighbor}",
          )

  if semantic_component_slack is not None:
    if not 0 <= semantic_component_slack <= 2:
      raise ValueError("exact degree-excess component budget requires slack 0..2")
    excess = []
    for left_word in range(1, 1 << left_width):
      degree = gp.quicksum(
        zero[left_word + (right_word << left_width)]
        for right_word in range(1, 1 << right_width)
      )
      variable = model.addVar(
        lb=0, ub=semantic_component_slack, vtype=GRB.INTEGER,
        name=f"left_degree_excess_{left_word}",
      )
      model.addConstr(variable >= degree - 1)
      excess.append(variable)
    for right_word in range(1, 1 << right_width):
      degree = gp.quicksum(
        zero[left_word + (right_word << left_width)]
        for left_word in range(1, 1 << left_width)
      )
      variable = model.addVar(
        lb=0, ub=semantic_component_slack, vtype=GRB.INTEGER,
        name=f"right_degree_excess_{right_word}",
      )
      model.addConstr(variable >= degree - 1)
      excess.append(variable)
    model.addConstr(
      gp.quicksum(excess) <= semantic_component_slack,
      name="semantic_component_degree_excess_budget",
    )

  # E is integral.  These two inequalities encode zero[row] <=> E(row)=0
  # exactly once global nonnegativity is imposed.
  for row, feature in enumerate(features):
    active = tuple(int(index) for index in np.flatnonzero(feature))
    energy = gp.quicksum(q[index] for index in active)
    upper = 2 * len(active)
    model.addConstr(energy >= 1 - zero[row], name=f"energy_lower_{row}")
    model.addConstr(energy <= upper * (1 - zero[row]), name=f"energy_zero_{row}")

  if symmetry_breaking:
    # Coordinate sorting is WLOG under permutations internal to each operand.
    for first in range(left_width - 1):
      model.addConstr(q[first] <= q[first + 1], name=f"left_linear_order_{first}")
    offset = left_width
    for first in range(right_width - 1):
      model.addConstr(
        q[offset + first] <= q[offset + first + 1],
        name=f"right_linear_order_{first}",
      )
    if left_width == right_width:
      model.addConstr(
        gp.quicksum(q[index] for index in range(left_width))
        <= gp.quicksum(q[offset + index] for index in range(right_width)),
        name="operand_side_order",
      )

  # A tiny seeded linear objective changes the branch preference without
  # changing feasibility.  SolutionLimit=1 returns the first complete geometry.
  rng = random.Random(seed)
  model.setObjective(
    gp.quicksum(rng.choice((-1, 1)) * q[index]
                for index in range(coefficient_count(width) - 1)),
    GRB.MINIMIZE,
  )
  return model, q, zero, features


def apply_start(q, zero, coefficients: Sequence[int], features: np.ndarray,
                support_size: int) -> bool:
  coefficients = tuple(map(int, coefficients))
  if len(coefficients) != features.shape[1]:
    return False
  energies = features @ np.asarray(coefficients, dtype=np.int16)
  zeros = energies == 0
  if int(np.count_nonzero(zeros)) != support_size or int(energies.min()) < 0:
    return False
  for index, value in enumerate(coefficients):
    q[index].Start = value
  for row, value in enumerate(zeros):
    zero[row].Start = int(value)
  return True


def run(
    modulus: int, left_width: int, right_width: int, support_size: int,
    constant: int, *, iterations: int, master_seconds: float,
    label_seconds: float, threads: int, seed: int, output_dir: Path,
    warm_cache: bool = False, symmetry_breaking: bool = True,
    iis_cuts: bool = True,
) -> dict:
  from gurobipy import GRB

  output_dir.mkdir(parents=True, exist_ok=True)
  checkpoint = output_dir / "iterations.jsonl"
  model, q, zero, features = build_master(
    left_width, right_width, support_size, constant,
    seed=seed, time_limit=master_seconds, threads=threads,
    symmetry_breaking=symmetry_breaking,
    zero_support_matching=(support_size == len(unit_residues(modulus))),
    semantic_component_slack=(
      support_size - len(unit_residues(modulus))
      if 0 <= support_size - len(unit_residues(modulus)) <= 2 else None
    ),
  )
  warm = cached_warm_start(modulus, left_width, right_width) if warm_cache else None
  warm_applied = bool(warm) and apply_start(q, zero, warm, features, support_size)

  prior_records = []
  if checkpoint.exists():
    prior_records = [json.loads(line) for line in checkpoint.read_text(
      encoding="utf-8").splitlines() if line.strip()]
  seen_supports = set()
  for record in prior_records:
    rows = tuple(map(int, record.get("zero_rows", ())))
    if len(rows) == support_size and record.get("label_status") == "unsat":
      identity = zero_support_identity(rows)
      if identity not in seen_supports:
        add_support_cut(model, zero, rows, support_size)
        seen_supports.add(identity)

  status = "iteration_limit"
  new_records = []
  total_started = time.monotonic()
  try:
    with checkpoint.open("a", encoding="utf-8") as handle:
      for iteration in range(iterations):
        master_started = time.monotonic()
        model.optimize()
        master_elapsed = time.monotonic() - master_started
        if model.SolCount == 0:
          if model.Status == GRB.INFEASIBLE:
            status = "master_exhausted_exact"
          else:
            status = "master_unknown"
          break
        coefficients = tuple(
          int(round(q[index].X)) for index in range(features.shape[1])
        )
        energies = features @ np.asarray(coefficients, dtype=np.int16)
        zero_rows = tuple(map(int, np.flatnonzero(energies == 0)))
        if int(energies.min()) < 0 or len(zero_rows) != support_size:
          raise RuntimeError("master emitted an invalid exact zero support")
        identity = zero_support_identity(zero_rows)
        label = solve_template(
          modulus, left_width, right_width, coefficients,
          timeout=label_seconds, threads=threads,
          seed=seed + len(prior_records) + iteration,
          metadata={"logic_benders_iteration": iteration,
                    "zero_support_identity": identity},
          extract_iis=iis_cuts,
        )
        monotone_edges = label.get("iis", {}).get(
          "monotone_zero_edge_core", []
        )
        monotone_rows = tuple(sorted({
          int(left_word) + (int(right_word) << left_width)
          for left_word, right_word in monotone_edges
        }))
        cut_kind = "monotone_iis_core" if monotone_rows else "exact_support"
        record = {
          "iteration": len(prior_records) + iteration,
          "zero_support_identity": identity,
          "zero_rows": list(zero_rows),
          "coefficients": list(coefficients),
          "constant": constant,
          "master_seconds": master_elapsed,
          "master_status": int(model.Status),
          "label_seconds": float(label.get("elapsed_seconds", 0.0)),
          "label_status": label["status"],
          "label_solver_status": label.get("solver_status"),
          "cut_kind": cut_kind if label["status"] == "unsat" else None,
          "cut_size": (
            len(monotone_rows) if monotone_rows else len(zero_rows)
          ) if label["status"] == "unsat" else None,
          "label_result": label,
        }
        handle.write(json.dumps(record, separators=(",", ":")) + "\n")
        handle.flush()
        new_records.append(record)
        if label["status"] == "sat":
          status = "sat"
          atomic_json(output_dir / "certificate.json", label)
          break
        if label["status"] != "unsat":
          status = "label_unknown"
          break
        if monotone_rows:
          add_monotone_core_cut(model, zero, monotone_rows)
        else:
          add_support_cut(model, zero, zero_rows, support_size)
        seen_supports.add(identity)
        # Starts are useful only for the first solve; retaining a now-cut start
        # can bias repair repeatedly toward the rejected geometry.
        for variable in (*tuple(q.values()), *tuple(zero.values())):
          variable.Start = GRB.UNDEFINED
  finally:
    model.dispose()

  all_records = prior_records + new_records
  counts = Counter(row["label_status"] for row in all_records)
  report = {
    "format": "cryptoqubo.maxq2-logic-benders.v1",
    "status": status,
    "modulus": modulus,
    "target": 1,
    "left_width": left_width,
    "right_width": right_width,
    "total_variables": left_width + right_width,
    "auxiliary_variables": 0,
    "coefficient_bound": 2,
    "constant": constant,
    "fixed_zero_support_size": support_size,
    "required_unit_semantics": len(unit_residues(modulus)),
    "zero_support_matching_enforced": (
      support_size == len(unit_residues(modulus))
    ),
    "hamming_one_endpoint_conflicts_enforced": (
      support_size != len(unit_residues(modulus))
    ),
    "exact_semantic_component_slack": (
      support_size - len(unit_residues(modulus))
      if 0 <= support_size - len(unit_residues(modulus)) <= 2 else None
    ),
    "symmetry_breaking": symmetry_breaking,
    "iis_cuts_enabled": iis_cuts,
    "warm_cache_requested": warm_cache,
    "warm_start_applied": warm_applied,
    "prior_iterations": len(prior_records),
    "new_iterations": len(new_records),
    "total_iterations": len(all_records),
    "label_status_counts": dict(sorted(counts.items())),
    "unique_support_cuts": len(seen_supports),
    "elapsed_seconds": time.monotonic() - total_started,
    "timeouts_are_not_cut": True,
    "cut_theorems": [
      (
        "At fixed support size K, sum(z[r] for r in rejected Z)<=K-1 "
        "excludes exactly that zero-set geometry; coefficient realizations "
        "with a different support remain feasible."
      ),
      (
        "If a labeling IIS contains no semantic-coverage constraint, its "
        "witnessed zero edges are monotone: every support containing them "
        "retains the infeasible subsystem, so sum(z[r] for r in core)<=|core|-1."
      ),
    ],
  }
  atomic_json(output_dir / "summary.json", report)
  return report


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--left-width", type=int, required=True)
  parser.add_argument("--right-width", type=int, required=True)
  parser.add_argument("--support-size", type=int)
  parser.add_argument("--constant", type=int, choices=(1, 2), default=1)
  parser.add_argument("--iterations", type=int, default=50)
  parser.add_argument("--master-seconds", type=float, default=30.0)
  parser.add_argument("--label-seconds", type=float, default=10.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=20260811)
  parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
  parser.add_argument("--warm-cache", action="store_true")
  parser.add_argument("--no-symmetry-breaking", action="store_true")
  parser.add_argument("--no-iis-cuts", action="store_true")
  args = parser.parse_args()
  support_size = args.support_size or len(unit_residues(args.modulus))
  report = run(
    args.modulus, args.left_width, args.right_width, support_size,
    args.constant, iterations=args.iterations,
    master_seconds=args.master_seconds, label_seconds=args.label_seconds,
    threads=args.threads, seed=args.seed, output_dir=args.output_dir,
    warm_cache=args.warm_cache,
    symmetry_breaking=not args.no_symmetry_breaking,
    iis_cuts=not args.no_iis_cuts,
  )
  print(json.dumps(report, indent=2))


if __name__ == "__main__":
  main()
