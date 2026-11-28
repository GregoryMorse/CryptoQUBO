#!/usr/bin/env python3
"""Re-exactify a fixed compact unit-log codebook at a smaller integer bound."""

from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
from scipy.linalg import qr
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_power_two_unit_log_qubo import (
  _exact_integer_coefficients,
  _features,
  _graph,
  _verify,
)


def _dense_boolean_features(variable_count: int) -> np.ndarray:
  """Return all quadratic Boolean features in itertools.product row order."""
  row_count = 1 << variable_count
  shifts = np.arange(variable_count - 1, -1, -1, dtype=np.uint64)
  row_numbers = np.arange(row_count, dtype=np.uint64)
  bits = ((row_numbers[:, None] >> shifts) & 1).astype(np.int8)
  first, second = np.triu_indices(variable_count, 1)
  return np.concatenate(
    (
      bits,
      bits[:, first] * bits[:, second],
      np.ones((row_count, 1), dtype=np.int8),
    ),
    axis=1,
  )


def _row_number(bits: tuple[int, ...]) -> int:
  value = 0
  for bit in bits:
    value = (value << 1) | bit
  return value


def _gurobi_integer_coefficients(
    feature_array: np.ndarray,
    required_energy: np.ndarray,
    zero_rows: tuple[int, ...],
    *,
    coefficient_bound: int,
    timeout: float,
    threads: int,
    soft_memory_limit_gb: float,
    lazy_separation_batch: int,
    start: tuple[float, ...] | None,
) -> tuple[tuple[int, ...] | None, str]:
  """Solve the fixed codebook directly over bounded integer coefficients."""
  try:
    import gurobipy as gp
  except ImportError as error:
    raise RuntimeError("gurobipy is required for backend=gurobi") from error

  feature_count = feature_array.shape[1]
  model = gp.Model("exact_power_two_unit_log_codebook")
  model.Params.OutputFlag = 1
  model.Params.TimeLimit = timeout
  model.Params.Threads = threads
  model.Params.MIPFocus = 1
  model.Params.Heuristics = 0.5
  model.Params.SoftMemLimit = soft_memory_limit_gb
  model.Params.LazyConstraints = 1
  model.Params.PreCrush = 1
  coefficients = model.addMVar(
    feature_count,
    lb=-coefficient_bound,
    ub=coefficient_bound,
    vtype=gp.GRB.INTEGER,
    name="q",
  )
  model.addMConstr(
    feature_array[np.asarray(zero_rows)],
    coefficients,
    "=",
    np.zeros(len(zero_rows)),
  )
  if start is not None and len(start) == feature_count:
    rounded = np.clip(
      np.rint(np.asarray(start)),
      -coefficient_bound,
      coefficient_bound,
    )
    coefficients.Start = rounded
  model.setObjective(0)
  separated_rows: set[int] = set()

  def separate(active_model, where) -> None:
    if where != gp.GRB.Callback.MIPSOL:
      return
    candidate = np.rint(
      np.asarray(active_model.cbGetSolution(coefficients))
    ).astype(np.int64)
    violations = required_energy - feature_array @ candidate
    rows = np.flatnonzero(violations > 0)
    if not len(rows):
      return
    unseen = rows
    if len(unseen) > lazy_separation_batch:
      order = np.argpartition(
        violations[unseen], -lazy_separation_batch
      )[-lazy_separation_batch:]
      unseen = unseen[order]
    for row in unseen:
      row = int(row)
      active = np.flatnonzero(feature_array[row])
      active_model.cbLazy(
        gp.quicksum(coefficients[int(column)] for column in active)
        >= int(required_energy[row])
      )
      separated_rows.add(row)

  model.optimize(separate)
  message = (
    f"Gurobi status={model.Status}, solutions={model.SolCount}, "
    f"nodes={model.NodeCount:g}, lazy_rows={len(separated_rows)}"
  )
  if not model.SolCount:
    return None, message
  result = tuple(int(round(value)) for value in coefficients.X)
  return result, message


def _rational_projection_coefficients(
    feature_array: np.ndarray,
    required_energy: np.ndarray,
    selected_rows: tuple[int, ...],
    floating: tuple[float, ...],
    *,
    maximum_denominator: int,
    zero_tolerance: float,
) -> tuple[tuple[int, ...] | None, str]:
  """Project onto all floating zero faces, then clear denominators exactly."""
  floating_array = np.asarray(floating, dtype=float)
  energies = feature_array @ floating_array
  minimum_residual = float(np.min(energies - required_energy))
  if minimum_residual < -zero_tolerance:
    return None, (
      "floating certificate fails exhaustive inequalities: "
      f"minimum residual={minimum_residual:g}"
    )
  zero_candidates = np.flatnonzero(
    (required_energy == 0) & (np.abs(energies) <= zero_tolerance)
  )
  zero_candidates = np.unique(np.concatenate((
    zero_candidates,
    np.asarray(selected_rows, dtype=np.int64),
  )))
  # Select a row-space basis numerically, then perform every subsequent
  # calculation over SymPy rationals.  Including every tight zero face avoids
  # perturbing an unselected valid assignment to negative energy.
  _, triangular, permutation = qr(
    feature_array[zero_candidates].astype(float).T,
    mode="economic",
    pivoting=True,
  )
  diagonal = np.abs(np.diag(triangular))
  rank = int(np.sum(diagonal > 1e-9))
  equality_rows = zero_candidates[permutation[:rank]]
  reduced, pivots = sp.Matrix(
    feature_array[equality_rows].astype(int)
  ).rref()
  free = tuple(
    column for column in range(feature_array.shape[1])
    if column not in pivots
  )
  denominators = tuple(dict.fromkeys((
    *range(1, min(maximum_denominator, 64) + 1),
    *(
      value for power in range(7, maximum_denominator.bit_length() + 1)
      for value in (3 * (1 << (power - 2)), 1 << power)
      if value <= maximum_denominator
    ),
    maximum_denominator,
  )))
  best: tuple[int, ...] | None = None
  best_score: tuple[int, int] | None = None
  for denominator in denominators:
    rational = [sp.S.Zero] * feature_array.shape[1]
    for column in free:
      rational[column] = sp.Rational(
        round(float(floating_array[column]) * denominator),
        denominator,
      )
    for row, pivot in enumerate(pivots):
      rational[pivot] = -sum(
        (
          reduced[row, column] * rational[column]
          for column in free if reduced[row, column]
        ),
        sp.S.Zero,
      )
    common = sp.ilcm(*(sp.denom(value) for value in rational))
    integers = tuple(int(value * common) for value in rational)
    divisor = math.gcd(*(abs(value) for value in integers))
    if divisor > 1:
      integers = tuple(value // divisor for value in integers)
    maximum = max(map(abs, integers))
    if maximum > (1 << 62) // feature_array.shape[1]:
      continue
    exact_energies = feature_array @ np.asarray(integers, dtype=np.int64)
    if not (
        np.all(exact_energies >= required_energy)
        and np.all(exact_energies[np.asarray(selected_rows)] == 0)
    ):
      continue
    score = (maximum, sum(value != 0 for value in integers))
    if best_score is None or score < best_score:
      best = integers
      best_score = score
  message = (
    f"tight_zero_rows={len(zero_candidates)}, rank={rank}, "
    f"denominators_tested={len(denominators)}"
  )
  return best, message


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("certificate", type=Path)
  parser.add_argument("--coefficient-bound", type=int, required=True)
  parser.add_argument("--timeout", type=float, default=3600)
  parser.add_argument(
    "--backend",
    choices=("scipy", "gurobi", "rational_projection"),
    default="scipy",
  )
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=32)
  parser.add_argument("--lazy-separation-batch", type=int, default=4096)
  parser.add_argument("--maximum-denominator", type=int, default=4096)
  parser.add_argument("--zero-tolerance", type=float, default=1e-7)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if args.maximum_denominator < 1:
    parser.error("maximum denominator must be positive")
  if args.zero_tolerance < 0:
    parser.error("zero tolerance must be nonnegative")
  payload = json.loads(args.certificate.read_text(encoding="utf-8"))
  attempt = next(
    candidate for candidate in payload["attempts"]
    if (
      candidate.get("status") in {"sat", "floating_sat"}
      and "selected_auxiliary_codebook" in candidate
    )
  )
  exponent = int(attempt["exponent"])
  generator = int(attempt.get("generator", 5))
  auxiliary_bits = int(attempt["auxiliary_variables"])
  original_bits = 2*(exponent-2)
  graph = _graph(exponent, generator)
  graph_set = set(graph)
  auxiliaries = tuple(itertools.product((0, 1), repeat=auxiliary_bits))
  selected = tuple(
    tuple(int(bit) for bit in row)
    for row in attempt["selected_auxiliary_codebook"]
  )
  started = time.perf_counter()
  solver_message = ""
  if args.backend in {"gurobi", "rational_projection"}:
    variable_count = original_bits + auxiliary_bits
    feature_array = _dense_boolean_features(variable_count)
    valid_original = np.fromiter(
      (tuple(original) in graph_set for original in itertools.product(
        (0, 1), repeat=original_bits
      )),
      dtype=bool,
    )
    required_energy = np.repeat(
      np.where(valid_original, 0, 1), len(auxiliaries)
    )
    zero_rows = tuple(_row_number(row) for row in selected)
    floating = attempt.get("floating_coefficients")
    if args.backend == "gurobi":
      coefficients, solver_message = _gurobi_integer_coefficients(
        feature_array,
        required_energy,
        zero_rows,
        coefficient_bound=args.coefficient_bound,
        timeout=args.timeout,
        threads=args.threads,
        soft_memory_limit_gb=args.soft_memory_limit_gb,
        lazy_separation_batch=args.lazy_separation_batch,
        start=tuple(float(value) for value in floating) if floating else None,
      )
    elif floating:
      coefficients, solver_message = _rational_projection_coefficients(
        feature_array,
        required_energy,
        zero_rows,
        tuple(float(value) for value in floating),
        maximum_denominator=args.maximum_denominator,
        zero_tolerance=args.zero_tolerance,
      )
    else:
      coefficients = None
      solver_message = "certificate has no floating coefficients"
  else:
    lifted = tuple(
      (original, auxiliary)
      for original in itertools.product((0, 1), repeat=original_bits)
      for auxiliary in auxiliaries
    )
    row_index = {row: index for index, row in enumerate(lifted)}
    zero_rows = tuple(
      row_index[(row[:original_bits], row[original_bits:])]
      for row in selected
    )
    features = tuple(
      _features(original+auxiliary) for original, auxiliary in lifted
    )
    coefficients = _exact_integer_coefficients(
      features,
      lifted,
      graph_set,
      zero_rows,
      coefficient_bound=args.coefficient_bound,
      timeout=args.timeout,
    )
  result: dict[str, object] = {
    "source": str(args.certificate),
    "exponent": exponent,
    "generator": generator,
    "auxiliary_variables": auxiliary_bits,
    "coefficient_bound": args.coefficient_bound,
    "seconds": time.perf_counter()-started,
    "solver": args.backend,
    "solver_message": solver_message,
  }
  if coefficients is None:
    result["status"] = "unsat_or_timeout"
  else:
    if args.backend in {"gurobi", "rational_projection"}:
      energies = feature_array @ np.asarray(coefficients, dtype=np.int64)
      valid_inequalities = bool(np.all(energies >= required_energy))
      selected_equalities = bool(np.all(
        energies[np.asarray(zero_rows)] == 0
      ))
      verified = valid_inequalities and selected_equalities
      witnesses = selected if verified else ()
      message = (
        "verified"
        if verified else
        "exhaustive integer energy verification failed"
      )
    else:
      verified, witnesses, message = _verify(
        exponent, auxiliary_bits, coefficients, generator
      )
    result.update({
      "status": "sat" if verified else "verification_failure",
      "verification": message,
      "coefficients": list(coefficients),
      "maximum_absolute_coefficient": max(map(abs, coefficients)),
      "nonzero_coefficients": sum(value != 0 for value in coefficients),
      "zero_witnesses": [list(row) for row in witnesses],
      "selected_auxiliary_codebook": [list(row) for row in selected],
    })
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps({"attempts": [result]}, indent=2) + "\n",
    encoding="utf-8",
  )
  print(json.dumps(result), flush=True)


if __name__ == "__main__":
  main()
