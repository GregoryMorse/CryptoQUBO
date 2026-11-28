#!/usr/bin/env python3
"""Scan every one-digit child of verified catalog charts.

Unlike a radix-only scan, this driver preserves the parent's chosen zero
representatives and tests that projected chart first.  The resulting problem
has only the quadratic coefficients as integer unknowns; there are no
transversal selector variables.  Every accepted child is exhaustively checked
by :func:`exact_projected_chart` before it is written.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
import math
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import is_prime_power_modulus
from scripts.construct_leaf_gap_tree import (
  atomic_json,
  exact_projected_chart,
  shared_radix,
)
from scripts.search_alternating_full_modular_qubo import (
  active_face_integer_coefficients,
  flat_to_modular_coefficients,
  primitive_integer_coefficients,
  search as continuous_chart_search,
  truth_table,
)
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  verify_existential_modular_multiplication_qubo,
)


def catalog_sources(path: Path, target: int) -> tuple[dict, ...]:
  payload = json.loads(path.read_text(encoding="utf-8"))
  sources = []
  for entry_index, entry in enumerate(payload["entries"]):
    if entry.get("relation") != "fixed_product":
      continue
    if int(entry.get("target", -1)) != 1:
      continue
    if int(entry["modulus"]) >= target:
      continue
    if entry.get("auxiliary_one_sets"):
      continue
    sources.append({
      "entry_index": entry_index,
      "modulus": int(entry["modulus"]),
      "target": 1,
      "left_basis": list(map(int, entry["left_basis"])),
      "right_basis": list(map(int, entry["right_basis"])),
      "auxiliary_bits": 0,
      "coefficients": list(map(int, entry["coefficients"])),
      "max_abs_coefficient": max(
        map(abs, map(int, entry["coefficients"])), default=0,
      ),
    })
  return tuple(sources)


def extension_edges(
    path: Path, target: int, maximum_variables: int,
    source_modulus: int = 0,
):
  """Return chart-distinct zero/one-digit edges in deterministic order."""
  edges = []
  for source in catalog_sources(path, target):
    if source_modulus and int(source["modulus"]) != source_modulus:
      continue
    required = {
      residue for residue in range(target)
      if math.gcd(residue, target) == 1
    }

    def options(basis):
      basis = tuple(map(int, basis))
      image = {0}
      for weight in basis:
        previous = tuple(image)
        image.update((value + weight) % target for value in previous)
      result = []
      if required <= image:
        result.append((basis, 0))
      result.extend(
        (basis + (addition,), addition)
        for addition in range(1, target)
        if required <= (
          image | {(value + addition) % target for value in image}
        )
      )
      return tuple(result)

    left_options = options(source["left_basis"])
    right_options = options(source["right_basis"])
    for left, left_digit in left_options:
      for right, right_digit in right_options:
        if len(left) + len(right) > maximum_variables:
          continue
        edges.append({
          "source": source,
          "left_basis": list(left),
          "right_basis": list(right),
          "left_digit": int(left_digit),
          "right_digit": int(right_digit),
        })
  return tuple(sorted(edges, key=lambda edge: (
    len(edge["left_basis"]) + len(edge["right_basis"]),
    not shared_radix(edge["left_basis"], edge["right_basis"]),
    -int(edge["source"]["modulus"]),
    int(edge["source"]["max_abs_coefficient"]),
    tuple(edge["left_basis"]), tuple(edge["right_basis"]),
  )))


def continuous_projected_chart(
    source: dict, modulus: int, left_basis, right_basis, *, timeout: float,
    threads: int, seed: int, iterations: int = 1,
):
  """Test one inherited chart by LP, then reconstruct an exact integer QUBO."""
  problem = ExistentialModularMultiplicationProblem(
    modulus, 1, tuple(left_basis), tuple(right_basis),
    _coverage_proved=True,
  )
  started = time.monotonic()
  coefficients, selected, history, status = continuous_chart_search(
    problem,
    timeout=timeout,
    iterations=iterations,
    initial_rows=min(4096, 1 << problem.n),
    separation_batch=min(8192, 1 << problem.n),
    seed=seed,
    threads=threads,
    source_modulus=None,
    source_target=1,
    top_k=1,
    perturb_groups=1,
    trade_repairs=0,
    initial_certificate=source,
    auxiliary_bits=0,
    positive_violation_is_infeasible=True,
  )
  report = {
    "status": status,
    "elapsed_seconds": time.monotonic() - started,
    "iterations": len(history),
    "history_tail": history[-1] if history else None,
  }
  if coefficients is None or status != "sat":
    # A positive optimum on any subset of global rows is already a sound
    # decision for that fixed chart: adding constraints cannot reduce it.
    # This is not a decision for the radix, whose other transversals remain
    # free.
    tail = history[-1] if history else {}
    if (
        status == "infeasible" or iterations == 1
        and "worst_global_violation" in tail
        and float(tail["worst_global_violation"]) > 1e-7
    ):
      report["status"] = "fixed_chart_lp_infeasible"
    return None, report
  bits, features, margins, _semantics, _groups = truth_table(problem)
  for flat in (
      active_face_integer_coefficients(
        coefficients, features, margins, selected,
      ),
      primitive_integer_coefficients(coefficients),
  ):
    if flat is None:
      continue
    exact = flat_to_modular_coefficients(flat, problem.n, 0)
    verified, message, witnesses = (
      verify_existential_modular_multiplication_qubo(problem, exact, 0)
    )
    if not verified:
      report["verification_message"] = message
      continue
    return {
      "format": "cryptoqubo.append-gap-tree-certificate.v1",
      "method": "projected-chart-continuous-lp-exactified",
      "status": "sat",
      "modulus": modulus,
      "target": 1,
      "left_basis": list(left_basis),
      "right_basis": list(right_basis),
      "auxiliary_bits": 0,
      "selected_rows": list(map(int, selected)),
      "coefficients": list(exact),
      "zero_witnesses": witnesses,
      "max_abs_coefficient": max(map(abs, exact)),
      "continuous_report": report,
    }, report
  report["status"] = "rational_reconstruction_failure"
  return None, report


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument(
    "--catalog", type=Path,
    default=Path("sat_qubo/data/qubo_mod_n_eq_k.json"),
  )
  parser.add_argument("--maximum-variables", type=int, required=True)
  parser.add_argument("--minimum-variables", type=int, default=0)
  parser.add_argument(
    "--source-modulus", type=int, default=0,
    help="restrict lifts to one parent modulus (0 means every parent)",
  )
  parser.add_argument("--coefficient-bound", type=int, default=4096)
  parser.add_argument("--separator-timeout", type=float, default=1.0)
  parser.add_argument(
    "--backend", choices=("continuous", "bounded-integer"),
    default="continuous",
    help="continuous is the fast feasibility pass; integer enforces max-Q",
  )
  parser.add_argument(
    "--chart-iterations", type=int, default=1,
    help="LP-guided representative updates after the inherited chart",
  )
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=17001)
  parser.add_argument("--stop-on-sat", action="store_true")
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not is_prime_power_modulus(args.modulus):
    parser.error(
      "non-prime-power moduli are solver-free CRT derivatives; scan their "
      "prime-power factors instead"
    )
  if args.shard_count < 1 or not 0 <= args.shard_index < args.shard_count:
    parser.error("shard-index must be in [0, shard-count)")
  if not 0 <= args.minimum_variables <= args.maximum_variables:
    parser.error("minimum-variables must not exceed maximum-variables")

  all_edges = extension_edges(
    args.catalog, args.modulus, args.maximum_variables,
    args.source_modulus,
  )
  eligible_edges = tuple(
    edge for edge in all_edges
    if len(edge["left_basis"]) + len(edge["right_basis"])
       >= args.minimum_variables
  )
  edges = eligible_edges[args.shard_index::args.shard_count]
  records = []
  counts = Counter()
  started = time.monotonic()
  if not edges:
    atomic_json(args.output, {
      "format": "cryptoqubo.catalog-parent-chart-extension-scan.v1",
      "status": "complete", "modulus": args.modulus, "target": 1,
      "catalog": str(args.catalog),
      "minimum_variables": args.minimum_variables,
      "maximum_variables": args.maximum_variables,
      "global_edge_count": len(all_edges),
      "eligible_edge_count": len(eligible_edges),
      "edge_count": 0, "processed": 0, "status_counts": {},
      "shard_count": args.shard_count, "shard_index": args.shard_index,
      "elapsed_seconds": time.monotonic() - started, "records": [],
    })
    print(json.dumps({
      "modulus": args.modulus, "edge_count": 0, "processed": 0,
      "status_counts": {}, "elapsed_seconds": time.monotonic() - started,
    }, indent=2, sort_keys=True))
    return
  for edge_index, edge in enumerate(edges):
    if args.backend == "continuous":
      certificate, attempt = continuous_projected_chart(
        edge["source"], args.modulus,
        tuple(edge["left_basis"]), tuple(edge["right_basis"]),
        timeout=args.separator_timeout, threads=args.threads,
        seed=args.seed + edge_index, iterations=args.chart_iterations,
      )
    else:
      certificate, attempts = exact_projected_chart(
        edge["source"], args.modulus,
        tuple(edge["left_basis"]), tuple(edge["right_basis"]),
        bounds=(args.coefficient_bound,), timeout=args.separator_timeout,
        threads=args.threads, seed=args.seed + edge_index,
      )
      attempt = attempts[-1]
    status = (
      "sat" if certificate is not None else
      "fixed_chart_lp_infeasible" if (
        args.backend == "continuous"
        and attempt["status"] == "fixed_chart_lp_infeasible"
      ) else
      "bounded_unsat" if (
        args.backend == "bounded-integer"
        and attempt["status"] == "infeasible"
      ) else
      "timeout"
    )
    record = {
      "edge_index": edge_index,
      "source_modulus": edge["source"]["modulus"],
      "source_entry_index": edge["source"]["entry_index"],
      "left_basis": edge["left_basis"],
      "right_basis": edge["right_basis"],
      "left_digit": edge["left_digit"],
      "right_digit": edge["right_digit"],
      "status": status,
      "attempt": attempt,
    }
    if certificate is not None:
      record.update(certificate)
    records.append(record)
    counts[status] += 1
    atomic_json(args.output, {
      "format": "cryptoqubo.catalog-parent-chart-extension-scan.v1",
      "status": "running",
      "modulus": args.modulus,
      "target": 1,
      "catalog": str(args.catalog),
      "maximum_variables": args.maximum_variables,
      "minimum_variables": args.minimum_variables,
      "global_edge_count": len(all_edges),
      "eligible_edge_count": len(eligible_edges),
      "shard_count": args.shard_count,
      "shard_index": args.shard_index,
      "coefficient_bound": args.coefficient_bound,
      "backend": args.backend,
      "chart_iterations": args.chart_iterations,
      "edge_count": len(edges),
      "processed": len(records),
      "status_counts": dict(sorted(counts.items())),
      "elapsed_seconds": time.monotonic() - started,
      "records": records,
    })
    if certificate is not None and args.stop_on_sat:
      break

  payload = json.loads(args.output.read_text(encoding="utf-8"))
  payload["status"] = "complete"
  atomic_json(args.output, payload)
  print(json.dumps({
    key: payload[key] for key in (
      "modulus", "edge_count", "processed", "status_counts",
      "elapsed_seconds",
    )
  }, indent=2, sort_keys=True))


if __name__ == "__main__":
  main()
