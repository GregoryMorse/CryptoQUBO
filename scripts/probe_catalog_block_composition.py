#!/usr/bin/env python3
"""Test whether two catalog QUBO geometries induce a target leaf chart.

For an additive split a+b=n, concatenate the two source radices on each
operand.  Target semantic representatives are ranked by the sum (and small
weighted variants) of the two source-certificate energies.  The target
separator is then tested LP-first at a fixed coefficient bound.  This tests a
block-composition hypothesis; it does not assert that source congruences
logically compose into the target congruence.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  verify_existential_modular_multiplication_qubo,
)
from scripts.probe_fixed_chart_basis_pairs import (
  atomic_json,
  continuous_chart_lp,
  selected_rows,
)
from scripts.scan_modular_basis_pair_catalog import qubo_features
from scripts.search_alternating_full_modular_qubo import (
  flat_to_modular_coefficients,
  truth_table,
)
from scripts.search_fixed_radix_transversal_benders import (
  solve_separator_oracle,
)


def parse_splits(value: str) -> tuple[tuple[int, int], ...]:
  result = []
  for item in value.split(","):
    left, separator, right = item.partition("+")
    if not separator:
      raise argparse.ArgumentTypeError("splits must look like 9+14,10+13")
    result.append((int(left), int(right)))
  return tuple(result)


def catalog_entries(path: Path) -> dict[int, dict]:
  payload = json.loads(path.read_text(encoding="utf-8"))
  return {int(entry["modulus"]): entry for entry in payload["entries"]}


def oriented(entry: dict, swapped: bool):
  left = tuple(map(int, entry["left_basis"]))
  right = tuple(map(int, entry["right_basis"]))
  return (right, left) if swapped else (left, right)


def source_energy(
    bits: np.ndarray, left_slice: slice, right_slice: slice,
    entry: dict, swapped: bool,
) -> np.ndarray:
  if swapped:
    state = np.concatenate((bits[:, right_slice], bits[:, left_slice]), axis=1)
  else:
    state = np.concatenate((bits[:, left_slice], bits[:, right_slice]), axis=1)
  coefficients = np.asarray(entry["coefficients"], dtype=np.float64)
  return qubo_features(state) @ coefficients


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--splits", type=parse_splits, required=True)
  parser.add_argument(
    "--catalog", type=Path,
    default=ROOT / "sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json",
  )
  parser.add_argument("--coefficient-bound", type=int, default=2)
  parser.add_argument("--lp-timeout", type=float, default=2.0)
  parser.add_argument("--integer-timeout", type=float, default=5.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=20260814)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  entries = catalog_entries(args.catalog)
  records = []
  certificate = None
  started = time.monotonic()
  experiment_index = 0
  for first_modulus, second_modulus in args.splits:
    if first_modulus + second_modulus != args.modulus:
      raise ValueError("every additive split must sum to the target modulus")
    first = entries[first_modulus]
    second = entries[second_modulus]
    for first_swap, second_swap in itertools.product((False, True), repeat=2):
      first_left, first_right = oriented(first, first_swap)
      second_left, second_right = oriented(second, second_swap)
      left = first_left + second_left
      right = first_right + second_right
      problem = ExistentialModularMultiplicationProblem(
        args.modulus, 1, left, right,
      )
      bits, features, margins, _semantics, groups = truth_table(problem)
      valid_rows = np.flatnonzero(margins == 0)

      a0 = 0
      a1 = len(first_left)
      b0 = a1
      b1 = b0 + len(second_left)
      ar0 = b1
      ar1 = ar0 + len(first_right)
      br0 = ar1
      br1 = br0 + len(second_right)
      first_energy = source_energy(
        bits, slice(a0, a1), slice(ar0, ar1), first, first_swap,
      )
      second_energy = source_energy(
        bits, slice(b0, b1), slice(br0, br1), second, second_swap,
      )
      hamming = bits.sum(axis=1, dtype=np.int64)
      row = np.arange(len(bits), dtype=np.int64)
      score_rules = (
        ("source_sum_min_hamming", 1000 * (first_energy + second_energy) + hamming),
        ("source_sum_max_hamming", 1000 * (first_energy + second_energy) - hamming),
        ("source_sum_lex", 100000 * (first_energy + second_energy) + row),
        ("source_sum_reverse_lex", 100000 * (first_energy + second_energy) - row),
        ("source_first_twice", 1000 * (2 * first_energy + second_energy) + hamming),
        ("source_second_twice", 1000 * (first_energy + 2 * second_energy) + hamming),
      )
      for chart_index, (chart, scores) in enumerate(score_rules):
        selected = selected_rows(groups, scores)
        lp = continuous_chart_lp(
          features, valid_rows, selected,
          bound=args.coefficient_bound, timeout=args.lp_timeout,
          threads=args.threads,
          seed=args.seed + 1009 * experiment_index + chart_index,
        )
        record = {
          "split": [first_modulus, second_modulus],
          "first_swapped": first_swap, "second_swapped": second_swap,
          "left_basis": list(left), "right_basis": list(right),
          "chart": chart, "selected_rows": list(selected), **lp,
        }
        if lp["status"] == "lp_survivor":
          exact = solve_separator_oracle(
            features, valid_rows, groups, selected,
            coefficient_bound=args.coefficient_bound,
            timeout=args.integer_timeout, threads=args.threads,
            seed=args.seed + 2003 * experiment_index + chart_index,
          )
          record["integer_status"] = exact["status"]
          record["integer_seconds"] = exact["elapsed_seconds"]
          if exact["status"] == "sat":
            coefficients = flat_to_modular_coefficients(
              exact["coefficients"], problem.n, 0,
            )
            verified, message, witnesses = (
              verify_existential_modular_multiplication_qubo(
                problem, coefficients, 0,
              )
            )
            if not verified:
              raise AssertionError(message)
            certificate = {
              "format": "cryptoqubo.catalog-block-composition.v1",
              "status": "sat", "method": "catalog-block-energy-chart",
              "modulus": args.modulus, "target": 1,
              "source_split": [first_modulus, second_modulus],
              "left_basis": list(left), "right_basis": list(right),
              "auxiliary_bits": 0, "chart": chart,
              "selected_rows": list(selected),
              "coefficients": list(coefficients),
              "zero_witnesses": witnesses,
              "max_abs_coefficient": max(map(abs, coefficients)),
            }
        records.append(record)
        atomic_json(args.output, {
          "status": "sat" if certificate else "running",
          "modulus": args.modulus, "records": records,
          "certificate": certificate,
          "elapsed_seconds": time.monotonic() - started,
        })
        if certificate is not None:
          print(json.dumps(certificate, indent=2))
          return
      experiment_index += 1
  atomic_json(args.output, {
    "status": "no_fixed_chart_sat", "global_status": "unknown",
    "modulus": args.modulus, "records": records, "certificate": None,
    "elapsed_seconds": time.monotonic() - started,
  })
  print(json.dumps({
    "status": "no_fixed_chart_sat", "global_status": "unknown",
    "records": len(records), "elapsed_seconds": time.monotonic() - started,
  }, indent=2))


if __name__ == "__main__":
  main()
