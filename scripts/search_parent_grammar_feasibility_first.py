#!/usr/bin/env python3
"""Search a small parent-radix grammar by feasibility before max-Q polishing.

The first phase asks only whether a candidate radix pair admits an exact
zero-auxiliary quadratic separator.  Only a verified feasible pair reaches
the coefficient-two phase.  This avoids spending bounded-integer effort on
radices that do not even support an unrestricted separator.
"""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import sys
import time

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import is_prime_power_modulus
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  verify_existential_modular_multiplication_qubo,
)
from scripts.construct_leaf_gap_tree import (
  atomic_json,
  one_shot_grouped_certificate,
)
from scripts.probe_fixed_chart_basis_pairs import chart_scores, selected_rows
from scripts.search_alternating_full_modular_qubo import (
  active_face_integer_coefficients,
  flat_to_modular_coefficients,
  primitive_integer_coefficients,
  truth_table,
)
from scripts.search_fixed_radix_transversal_benders import (
  solve_separator_oracle,
)


def candidate_pairs(left_path: Path, right_path: Path):
  left = tuple(dict.fromkeys(
    tuple(map(int, basis))
    for basis in json.loads(left_path.read_text(encoding="utf-8"))
  ))
  right = tuple(dict.fromkeys(
    tuple(map(int, basis))
    for basis in json.loads(right_path.read_text(encoding="utf-8"))
  ))
  return tuple((l, r) for l in left for r in right)


def continuous_fixed_chart(
    features, margins, selected, *, bound: int, timeout: float,
    threads: int, seed: int,
):
  """Constraint-generate an exact continuous fixed-chart feasibility LP."""
  import gurobipy as gp
  from gurobipy import GRB

  model = gp.Model("unrestricted_fixed_chart")
  model.Params.OutputFlag = 0
  model.Params.Presolve = 2
  model.Params.Threads = threads
  model.Params.SoftMemLimit = 3.0
  model.Params.Seed = seed
  deadline = time.monotonic() + timeout
  coefficient_lb = -GRB.INFINITY if bound <= 0 else -bound
  coefficient_ub = GRB.INFINITY if bound <= 0 else bound
  q = model.addMVar(
    features.shape[1], lb=coefficient_lb, ub=coefficient_ub,
    vtype=GRB.CONTINUOUS, name="q",
  )
  violation = model.addVar(lb=0.0, ub=1.0, name="violation")
  active = set()

  def add_rows(rows):
    new = tuple(int(row) for row in rows if int(row) not in active)
    if not new:
      return
    chosen = np.asarray(new, dtype=np.int64)
    model.addConstr(
      features[chosen].astype(float) @ q + violation >= margins[chosen]
    )
    active.update(new)

  stride = max(1, len(features) // min(4096, len(features)))
  add_rows(range(0, len(features), stride))
  model.addMConstr(
    features[np.asarray(selected, dtype=np.int64)], q, GRB.EQUAL,
    np.zeros(len(selected), dtype=np.float64),
  )
  model.setObjective(violation, GRB.MINIMIZE)
  started = time.monotonic()
  report = {'status': 'unknown', 'solver_status': None,
            'seconds': 0.0, 'rounds': 0, 'active_rows': len(active)}
  try:
    rounds = 0
    values = None
    while time.monotonic() < deadline:
      model.Params.TimeLimit = max(0.01, deadline - time.monotonic())
      model.optimize()
      rounds += 1
      report = {
        "status": "unknown", "solver_status": int(model.Status),
        "seconds": time.monotonic() - started, "rounds": rounds,
        "active_rows": len(active),
      }
      if model.Status == GRB.INFEASIBLE:
        report["status"] = "bounded_lp_infeasible"
        return None, report
      if not model.SolCount:
        return None, report
      if float(violation.X) > 1e-7:
        report["minimum_violation"] = float(violation.X)
        # A positive incumbent at the time limit is not the LP minimum.
        # Reject only after the solver actually establishes optimality.
        report["status"] = positive_violation_status(int(model.Status))
        return None, report
      values = np.asarray(q.X, dtype=np.float64)
      gaps = margins - features @ values
      violated = np.flatnonzero(gaps > 1e-7)
      if not len(violated):
        break
      ranked = sorted(map(int, violated), key=lambda row: gaps[row], reverse=True)
      add_rows(ranked[:8192])
    if values is None or np.max(margins - features @ values) > 1e-7:
      return None, report
    for exact in (
      active_face_integer_coefficients(
        values, features, margins, selected,
      ),
      primitive_integer_coefficients(values),
    ):
      if exact is not None:
        report["status"] = "sat_exactified"
        return tuple(map(int, exact)), report
    report["status"] = "exactification_failed"
    return None, report
  finally:
    model.dispose()


def positive_violation_status(solver_status: int) -> str:
  """Keep timed-out positive incumbents distinct from an optimal rejection."""
  return 'bounded_lp_infeasible' if solver_status == 2 else 'unknown'


def verified_certificate(modulus, left, right, selected, flat, method):
  problem = ExistentialModularMultiplicationProblem(
    modulus, 1, tuple(left), tuple(right), _coverage_proved=True,
  )
  coefficients = flat_to_modular_coefficients(flat, problem.n, 0)
  verified, message, witnesses = verify_existential_modular_multiplication_qubo(
    problem, coefficients, 0,
  )
  if not verified:
    return None, message
  return {
    "format": "cryptoqubo.parent-grammar-feasibility-first-certificate.v1",
    "status": "sat", "method": method,
    "modulus": modulus, "target": 1,
    "left_basis": list(left), "right_basis": list(right),
    "auxiliary_bits": 0, "selected_rows": list(map(int, selected)),
    "coefficients": list(coefficients), "zero_witnesses": witnesses,
    "max_abs_coefficient": max(map(abs, coefficients), default=0),
    "nnz": sum(value != 0 for value in coefficients),
    "l1": sum(map(abs, coefficients)),
  }, message


def solve_pair(task):
  (
    index, modulus, left, right, chart_count, lp_bound, lp_timeout,
    grouped_timeout, q2_timeout, threads, seed,
  ) = task
  problem = ExistentialModularMultiplicationProblem(
    modulus, 1, tuple(left), tuple(right), _coverage_proved=True,
  )
  bits, features, margins, _semantics, groups = truth_table(problem)
  valid_rows = np.flatnonzero(margins == 0)
  attempts = []
  feasible = []
  q2 = []
  for chart_index, (name, scores) in enumerate(chart_scores(bits, seed + index)):
    if chart_index >= chart_count:
      break
    selected = selected_rows(groups, scores)
    flat, report = continuous_fixed_chart(
      features, margins, selected, bound=lp_bound, timeout=lp_timeout,
      threads=threads, seed=seed + 1009 * index + chart_index,
    )
    attempts.append({"phase": "feasibility_lp", "chart": name, **report})
    if flat is None:
      continue
    certificate, message = verified_certificate(
      modulus, left, right, selected, flat, "fixed-chart-continuous-feasibility",
    )
    if certificate is None:
      attempts[-1]["verification"] = message
      continue
    feasible.append(certificate)
    polished = solve_separator_oracle(
      features, valid_rows, groups, selected,
      coefficient_bound=2, timeout=q2_timeout, threads=threads,
      seed=seed + 2003 * index + chart_index,
    )
    attempts.append({
      "phase": "fixed_chart_q2", "chart": name,
      "status": polished["status"],
      "seconds": polished["elapsed_seconds"],
    })
    if polished["status"] == "sat":
      certificate, message = verified_certificate(
        modulus, left, right, selected, polished["coefficients"],
        "fixed-chart-maxq2-polish",
      )
      if certificate is None:
        raise AssertionError(message)
      q2.append(certificate)
      break

  # Only invoke the selector-bearing grouped model when cheap fixed charts did
  # not establish feasibility.  This is still an unrestricted feasibility
  # search, never a max-Q2-first solve.
  if not feasible:
    certificate, report = one_shot_grouped_certificate(
      modulus, tuple(left), tuple(right), coefficient_bound=None,
      timeout=grouped_timeout, threads=threads,
    )
    attempts.append({"phase": "grouped_feasibility", **report})
    if certificate is not None:
      feasible.append(certificate)

  # A feasible radix whose discovered chart did not polish at Q=2 receives
  # one unrestricted representative redesign at Q=2.
  if feasible and not q2:
    certificate, report = one_shot_grouped_certificate(
      modulus, tuple(left), tuple(right), coefficient_bound=2,
      timeout=q2_timeout, threads=threads,
    )
    attempts.append({"phase": "grouped_q2_polish", **report})
    if certificate is not None:
      q2.append(certificate)

  best_feasible = min(
    feasible,
    key=lambda row: (row["max_abs_coefficient"], row.get("nnz", 10**9),
                     row.get("l1", 10**9)),
    default=None,
  )
  return {
    "index": index, "left_basis": list(left), "right_basis": list(right),
    "status": "q2_sat" if q2 else "feasible" if feasible else "unknown",
    "feasible_certificate": best_feasible,
    "q2_certificate": q2[0] if q2 else None,
    "attempts": attempts,
  }


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--left-bases", type=Path, required=True)
  parser.add_argument("--right-bases", type=Path, required=True)
  parser.add_argument("--workers", type=int, default=4)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--chart-count", type=int, default=12)
  parser.add_argument(
    "--lp-bound", type=int, default=0,
    help="continuous feasibility coefficient bound; 0 means unrestricted",
  )
  parser.add_argument("--lp-timeout", type=float, default=2.0)
  parser.add_argument("--grouped-timeout", type=float, default=10.0)
  parser.add_argument("--q2-timeout", type=float, default=10.0)
  parser.add_argument("--seed", type=int, default=230611)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not is_prime_power_modulus(args.modulus):
    parser.error(
      "non-prime-power moduli are solver-free CRT derivatives; search their "
      "prime-power factors instead"
    )
  pairs = candidate_pairs(args.left_bases, args.right_bases)
  tasks = [
    (
      index, args.modulus, left, right, args.chart_count, args.lp_bound,
      args.lp_timeout, args.grouped_timeout, args.q2_timeout, args.threads,
      args.seed,
    )
    for index, (left, right) in enumerate(pairs)
  ]
  records = []
  counts = Counter()
  started = time.monotonic()
  args.output.parent.mkdir(parents=True, exist_ok=True)
  with ProcessPoolExecutor(max_workers=args.workers) as executor:
    futures = [executor.submit(solve_pair, task) for task in tasks]
    for future in as_completed(futures):
      row = future.result()
      records.append(row)
      counts[row["status"]] += 1
      atomic_json(args.output, {
        "format": "cryptoqubo.parent-grammar-feasibility-first.v1",
        "status": "running", "modulus": args.modulus,
        "pair_count": len(pairs), "processed": len(records),
        "status_counts": dict(sorted(counts.items())),
        "records": sorted(records, key=lambda item: item["index"]),
        "elapsed_seconds": time.monotonic() - started,
      })
      if row["status"] == "q2_sat":
        for pending in futures:
          pending.cancel()
        break
  payload = json.loads(args.output.read_text(encoding="utf-8"))
  payload["status"] = "q2_sat" if counts["q2_sat"] else "complete"
  atomic_json(args.output, payload)
  print(json.dumps({
    key: payload[key] for key in (
      "status", "pair_count", "processed", "status_counts",
      "elapsed_seconds",
    )
  }, indent=2))


if __name__ == "__main__":
  main()
