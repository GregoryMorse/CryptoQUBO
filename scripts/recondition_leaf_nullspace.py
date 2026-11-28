#!/usr/bin/env python3
"""Reduce exact leaf coefficients by rationalizing only zero-nullspace freedom."""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  verify_existential_modular_multiplication_qubo,
)
from scripts.search_alternating_full_modular_qubo import (
  certificate_initial_codebook,
  flat_to_modular_coefficients,
  load_initial_certificate,
  truth_table,
)


def parse_limits(value: str):
  return tuple(sorted(set(int(part) for part in value.split(",") if part)))


def primitive(values):
  denominator = math.lcm(*(int(value.q) for value in values))
  integers = tuple(int(value * denominator) for value in values)
  divisor = math.gcd(*(abs(value) for value in integers))
  return tuple(value // divisor for value in integers) if divisor > 1 else integers


def nullspace_round(equalities, point, denominator_limit, *, common_grid=False):
  matrix = sp.Matrix(equalities.astype(int).tolist())
  rref, pivots = matrix.rref()
  pivot_set = set(pivots)
  free = [index for index in range(matrix.cols) if index not in pivot_set]
  exact = [sp.Rational(0) for _ in range(matrix.cols)]
  for index in free:
    value = (
      Fraction(round(float(point[index]) * denominator_limit),
               denominator_limit)
      if common_grid else
      Fraction(float(point[index])).limit_denominator(denominator_limit)
    )
    exact[index] = sp.Rational(value.numerator, value.denominator)
  for row, pivot in enumerate(pivots):
    exact[pivot] = -sum(rref[row, index] * exact[index] for index in free)
  return primitive(exact), len(pivots), len(free)


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificate", type=Path)
  parser.add_argument("--limits", type=parse_limits,
                      default=(4, 8, 16, 32, 64, 128, 256, 512, 1024))
  parser.add_argument(
    "--preserve-tight-valid", action="store_true",
    help="also preserve every numerically tight valid zero, not only the codebook",
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  source = load_initial_certificate(args.certificate)
  if int(source.get("auxiliary_bits", source.get("auxiliary_count", 0))):
    raise ValueError("nullspace reconditioner currently requires aux=0")
  problem = ExistentialModularMultiplicationProblem(
    int(source["modulus"]), int(source.get("target", 1)),
    tuple(map(int, source["left_basis"])),
    tuple(map(int, source["right_basis"])),
  )
  exact_source = tuple(map(int, source["coefficients"]))
  bits, features, margins, _semantics, groups = truth_table(problem)
  stored_continuous = source.get("continuous_coefficients")
  source_float = np.asarray(
    stored_continuous if stored_continuous else exact_source,
    dtype=np.float64,
  )
  source_energies = features @ source_float
  stored_selected = source.get("selected_rows")
  if stored_selected:
    selected = tuple(map(int, stored_selected))
  elif str(source.get("method", "")).startswith("solver-free-"):
    parent = load_initial_certificate(Path(source["source"]))
    selected = certificate_initial_codebook(problem, bits, groups, parent)
  else:
    selected = tuple(
      int(group[np.argmin(source_energies[group])]) for group in groups
    )
  if len(selected) != len(groups) or any(
      row not in set(map(int, group))
      for row, group in zip(selected, groups)
  ):
    raise ValueError("stored/projected selected rows do not match semantics")
  # Normalize an exact ray before rationalizing free coordinates.  A stored
  # continuous LP point already has the intended unit margin and avoids the
  # conditioning artifacts of a prior integer reconstruction.
  valid_mask = margins == 0
  invalid_minimum = float(np.min(source_energies[~valid_mask]))
  if invalid_minimum <= 0:
    raise ValueError("floating source evaluation lost its positive gap")
  point = source_float if stored_continuous else source_float / invalid_minimum
  tight_valid = tuple(map(int, np.flatnonzero(
    (margins == 0) & (np.abs(source_energies) <= 1e-7)
  )))
  equality_rows = tuple(sorted(
    set(selected) | (set(tight_valid) if args.preserve_tight_valid else set())
  ))
  equalities = features[np.asarray(equality_rows, dtype=np.int64)]
  attempts = []
  best = None
  witnesses = ()
  started = time.monotonic()
  for limit in args.limits:
    for rounding in ("common_grid", "farey"):
      flat, rank, freedom = nullspace_round(
        equalities, point, limit, common_grid=rounding == "common_grid",
      )
    # Cheap vectorized rejection; equality is already exact by construction.
      energies = features @ np.asarray(flat, dtype=np.float64)
      minimum_valid = float(np.min(energies[valid_mask]))
      minimum_invalid = float(np.min(energies[~valid_mask]))
      candidate_ok = (
        minimum_valid >= -1e-6
        and minimum_invalid >= 1 - 1e-6
        and all(abs(float(energies[row])) <= 1e-6 for row in selected)
      )
      record = {
        "denominator_limit": limit, "rounding": rounding,
        "rank": rank, "freedom": freedom,
        "max_abs_coefficient": max(map(abs, flat)),
        "minimum_valid_energy": minimum_valid,
        "minimum_invalid_energy": minimum_invalid,
        "candidate_ok": bool(candidate_ok),
      }
      if candidate_ok:
        modular = flat_to_modular_coefficients(flat, problem.n, 0)
        verified, message, witnesses = (
          verify_existential_modular_multiplication_qubo(problem, modular, 0)
        )
        record["verified"] = verified
        record["message"] = message
        if verified:
          best = modular
          attempts.append(record)
          break
      attempts.append(record)
    if best is not None:
      break
  payload = {
    "method": "selected-zero-exact-nullspace-rational-reconditioning",
    "status": "sat" if best is not None else "unknown",
    "modulus": problem.modulus, "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis), "auxiliary_bits": 0,
    "source": str(args.certificate),
    "source_max_abs_coefficient": max(map(abs, exact_source)),
    "source_minimum_invalid_energy": invalid_minimum,
    "selected_rows": list(selected),
    "tight_valid_rows": list(tight_valid),
    "preserved_tight_valid": bool(args.preserve_tight_valid),
    "equality_rows": list(equality_rows), "attempts": attempts,
    "coefficients": list(best) if best is not None else [],
    "zero_witnesses": witnesses,
    "elapsed_seconds": time.monotonic() - started,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    "status": payload["status"], "attempts": attempts,
    "seconds": payload["elapsed_seconds"],
  }, indent=2))


if __name__ == "__main__":
  main()
