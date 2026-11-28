#!/usr/bin/env python3
"""Solver-free fixed-codebook QUBO construction by half-space projections."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sys
import time

for _thread_env in (
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
  os.environ.setdefault(_thread_env, "1")

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  verify_existential_modular_multiplication_qubo,
)
from scripts.search_alternating_full_modular_qubo import (
  active_face_integer_coefficients,
  certificate_initial_codebook,
  flat_to_modular_coefficients,
  load_initial_certificate,
  parse_basis,
  primitive_integer_coefficients,
  truth_table,
)


def orthogonal_null_projector(equalities: np.ndarray) -> np.ndarray:
  """Return the orthogonal projector onto null(equalities)."""
  _, singular, vh = np.linalg.svd(equalities.astype(float), full_matrices=True)
  tolerance = max(equalities.shape) * np.finfo(float).eps * (
    singular[0] if len(singular) else 0.0
  )
  rank = int(np.sum(singular > tolerance))
  null = vh[rank:].T
  return null @ null.T


def automatic_gap_lift_bases(certificate: dict, modulus: int):
  """Append the deterministic coverage weight ``modulus-source_modulus``.

  The source bases are checked directly rather than trusted.  If their subset
  sums cover 0..p and q-p <= p+1, appending q-p covers 0..q, hence every
  target residue.  This is the solver-free radix part of the band lift.
  """
  source_modulus = int(certificate["modulus"])
  gap = int(modulus) - source_modulus
  if gap <= 0 or gap > source_modulus + 1:
    raise ValueError(
      "automatic gap lift requires p < q <= 2p+1"
    )

  def lift(name: str):
    source = tuple(map(int, certificate[name]))
    reachable = 1
    for weight in source:
      if weight <= 0:
        raise ValueError("automatic gap lift requires positive weights")
      reachable |= reachable << weight
    if any(not ((reachable >> value) & 1)
           for value in range(source_modulus + 1)):
      raise ValueError(f"source {name} does not cover 0..p")
    target = source + (gap,)
    reachable |= reachable << gap
    if any(not ((reachable >> value) & 1)
           for value in range(modulus + 1)):
      raise AssertionError("gap-lift coverage lemma failed")
    return target

  return lift("left_basis"), lift("right_basis")


def construct(features, margins, selected, *, iterations, batch,
              sweeps, tolerance, relaxation, coefficient_bound=None,
              initial=None):
  equality = features[np.asarray(selected, dtype=np.int64)]
  projector = orthogonal_null_projector(equality)
  q = (
    np.zeros(features.shape[1], dtype=np.float64)
    if initial is None else projector @ np.asarray(initial, dtype=np.float64)
  )
  if q.shape != (features.shape[1],):
    raise ValueError("initial continuous point has the wrong feature count")
  active = []
  active_set = set()
  history = []
  for iteration in range(iterations):
    for _ in range(sweeps):
      for row in active:
        vector = features[row].astype(float)
        projected = projector @ vector
        norm = float(projected @ projected)
        gap = float(margins[row] - vector @ q)
        if gap > tolerance and norm > 1e-14:
          q += relaxation * gap / norm * projected
      if coefficient_bound is not None:
        # Each column of P is the projected coordinate normal.  These are
        # exact half-space projections inside null(equalities), so cycling
        # them with the energy rows targets the bounded-L-infinity feasible
        # intersection without an LP/MIP solver.
        for coordinate in range(features.shape[1]):
          normal = projector[:, coordinate]
          norm = float(projector[coordinate, coordinate])
          if norm <= 1e-14:
            continue
          if q[coordinate] > coefficient_bound + tolerance:
            q -= relaxation * (
              q[coordinate] - coefficient_bound
            ) / norm * normal
          elif q[coordinate] < -coefficient_bound - tolerance:
            q += relaxation * (
              -coefficient_bound - q[coordinate]
            ) / norm * normal
    energies = features @ q
    gaps = margins - energies
    box_violation = (
      max(0.0, float(np.max(np.abs(q))) - coefficient_bound)
      if coefficient_bound is not None else 0.0
    )
    worst = max(float(np.max(gaps)), box_violation)
    history.append({
      "iteration": iteration, "worst_violation": worst,
      "energy_violation": float(np.max(gaps)),
      "box_violation": box_violation,
      "continuous_max_abs": float(np.max(np.abs(q))),
      "active_constraints": len(active),
      "selected_residual": float(np.max(np.abs(equality @ q))),
    })
    if worst <= tolerance:
      return q, history, "feasible"
    candidates = np.flatnonzero(gaps > tolerance)
    candidates = sorted(
      map(int, candidates), key=lambda row: (-gaps[row], row)
    )
    added = 0
    for row in candidates:
      if row in active_set:
        continue
      projected = projector @ features[row].astype(float)
      if float(projected @ projected) <= 1e-14:
        return None, history, "projected-obstruction"
      active.append(row)
      active_set.add(row)
      added += 1
      if added >= batch:
        break
    if not added and candidates:
      # All violated rows are active; extra cyclic sweeps are then the only
      # needed operation, so continue without modifying the working set.
      continue
  return q, history, "iteration-limit"


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("source", type=Path)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--left-basis", type=parse_basis)
  parser.add_argument("--right-basis", type=parse_basis)
  parser.add_argument(
    "--append-gap", action="store_true",
    help="derive both target bases by appending q-p to the source bases",
  )
  parser.add_argument("--iterations", type=int, default=500)
  parser.add_argument("--batch", type=int, default=32)
  parser.add_argument("--sweeps", type=int, default=8)
  parser.add_argument("--tolerance", type=float, default=1e-8)
  parser.add_argument("--relaxation", type=float, default=1.0)
  parser.add_argument(
    "--coefficient-bound", type=float,
    help="solver-free continuous L-infinity bound imposed during projection",
  )
  parser.add_argument(
    "--initial-continuous", type=Path,
    help="resume from continuous_coefficients in a prior checkpoint",
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  source = load_initial_certificate(args.source)
  if args.append_gap:
    if args.left_basis is not None or args.right_basis is not None:
      parser.error("--append-gap cannot be combined with explicit bases")
    left_basis, right_basis = automatic_gap_lift_bases(source, args.modulus)
  else:
    if args.left_basis is None or args.right_basis is None:
      parser.error("provide both bases or use --append-gap")
    left_basis, right_basis = args.left_basis, args.right_basis
  problem = ExistentialModularMultiplicationProblem(
    args.modulus, 1, left_basis, right_basis,
  )
  bits, features, margins, _semantics, groups = truth_table(problem)
  selected = certificate_initial_codebook(problem, bits, groups, source)
  if selected is None:
    raise ValueError("source certificate cannot project to target codebook")
  initial = None
  if args.initial_continuous is not None:
    checkpoint = json.loads(args.initial_continuous.read_text(encoding="utf-8"))
    initial = checkpoint.get("continuous_coefficients")
    if not initial:
      raise ValueError("checkpoint has no continuous_coefficients")
    checkpoint_rows = checkpoint.get("selected_rows")
    if checkpoint_rows and tuple(map(int, checkpoint_rows)) != selected:
      raise ValueError("checkpoint selected rows do not match this lift")
  started = time.monotonic()
  q, history, status = construct(
    features, margins, selected, iterations=args.iterations,
    batch=args.batch, sweeps=args.sweeps, tolerance=args.tolerance,
    relaxation=args.relaxation, coefficient_bound=args.coefficient_bound,
    initial=initial,
  )
  exact = ()
  witnesses = ()
  message = status
  if q is not None and status == "feasible":
    candidates = (
      active_face_integer_coefficients(q, features, margins, selected),
      primitive_integer_coefficients(q),
    )
    for flat in candidates:
      if flat is None:
        continue
      candidate = flat_to_modular_coefficients(flat, problem.n, 0)
      verified, message, witnesses = (
        verify_existential_modular_multiplication_qubo(problem, candidate, 0)
      )
      if verified:
        exact = candidate
        status = "sat"
        break
    if not exact:
      status = "exactification-failure"
  payload = {
    "method": "solver-free-cyclic-halfspace-projection",
    "status": status, "message": message,
    "modulus": problem.modulus, "target": 1,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "auxiliary_bits": 0, "source": str(args.source),
    "selected_rows": list(map(int, selected)),
    "continuous_coefficient_bound": args.coefficient_bound,
    "initial_continuous": (
      str(args.initial_continuous) if args.initial_continuous else None
    ),
    "iterations_completed": len(history), "history": history,
    "continuous_coefficients": list(map(float, q)) if q is not None else [],
    "coefficients": list(exact), "zero_witnesses": witnesses,
    "elapsed_seconds": time.monotonic() - started,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    "status": status, "iterations": len(history),
    "worst": history[-1]["worst_violation"] if history else None,
    "active": history[-1]["active_constraints"] if history else 0,
    "seconds": payload["elapsed_seconds"],
  }, indent=2))


if __name__ == "__main__":
  main()
