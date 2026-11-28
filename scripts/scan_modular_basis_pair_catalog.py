#!/usr/bin/env python3
"""Exhaustively scan complete radix-basis pairs for zero-auxiliary QUBOs.

The feasibility model is the zero-substitution ideal-QUBO model specialized
to semantic fibers.  Singleton fibers become exact zero-energy equalities;
the continuous relaxation analytically eliminates the remaining representative
selectors, and only survivors reach the exact binary-selector integer model.
Integer candidates are checked over the complete truth table.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import functools
import itertools
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.factoring_qubo import find_valid_bases


def parse_basis_list(
    path: Path | None,
    modulus: int,
    width: int,
    family: str,
    boundary_offsets: tuple[int, ...],
    cover: set[int] | None = None,
):
  if path is None:
    if family == "modular-cover":
      if cover is None:
        raise ValueError("modular-cover basis family requires a residue cover")
      return list(
        find_valid_bases(modulus, width, cover=cover, nowrap=False)
      )
    bases = list(find_valid_bases(modulus, width, nowrap=True))
    if family == "boundary":
      totals = {modulus - 1 + offset for offset in boundary_offsets}
      bases = [basis for basis in bases if sum(basis) in totals]
    return bases
  payload = json.loads(path.read_text(encoding="utf-8"))
  return [tuple(map(int, basis)) for basis in payload]


def uniform_basis_width(
    bases: list[tuple[int, ...]], label: str,
) -> int:
  if not bases:
    raise ValueError(f"{label} basis list is empty")
  widths = {len(basis) for basis in bases}
  if len(widths) != 1:
    raise ValueError(f"{label} basis file mixes widths: {sorted(widths)}")
  return widths.pop()


def square_output_bases(
    modulus: int,
    width: int,
    family: str,
) -> list[tuple[int, ...]]:
  if family == "complete-all":
    return list(find_valid_bases(modulus, width, nowrap=True))
  if family != "modular-cover":
    raise ValueError(f"unsupported square output family {family!r}")
  residues = {value * value % modulus for value in range(modulus)}
  return [
    tuple(map(int, basis))
    for basis in find_valid_bases(
      modulus, width, cover=residues, nowrap=False
    )
    if all(int(weight) % modulus for weight in basis)
  ]


def parse_integer_tuple(value: str) -> tuple[int, ...]:
  try:
    result = tuple(int(part) for part in value.split(",") if part)
  except ValueError as error:
    raise argparse.ArgumentTypeError("expected comma-separated integers") from error
  if not result:
    raise argparse.ArgumentTypeError("expected at least one integer")
  return result


def parse_string_tuple(value: str) -> tuple[str, ...]:
  return tuple(part.strip() for part in value.split(",") if part.strip())


def is_prime(value: int) -> bool:
  if value < 2:
    return False
  if value % 2 == 0:
    return value == 2
  return all(value % divisor for divisor in range(3, math.isqrt(value) + 1, 2))


def canonical_product_target(modulus: int, target: int) -> int:
  """Canonical representative under multiplication by units modulo n."""
  target %= modulus
  return 0 if target == 0 else math.gcd(modulus, target)


def direct_prime_zero_coefficients(
    left_width: int, right_width: int
) -> list[int]:
  """Return ``Hamming(left)*Hamming(right)`` in scanner feature order."""
  variable_count = left_width + right_width
  coefficients = [0] * variable_count
  coefficients.extend(
    int(first < left_width <= second)
    for first in range(variable_count)
    for second in range(first + 1, variable_count)
  )
  coefficients.append(0)
  return coefficients


def qubo_features(bits: np.ndarray) -> np.ndarray:
  columns = [bits]
  for first in range(bits.shape[1]):
    for second in range(first + 1, bits.shape[1]):
      columns.append(
        (bits[:, first] * bits[:, second])[:, np.newaxis]
      )
  columns.append(np.ones((len(bits), 1), dtype=np.int8))
  return np.concatenate(columns, axis=1).astype(np.float64)


def complement_invariant_equalities(variable_count: int) -> np.ndarray:
  """Return coefficient rows imposing ``Q(x) == Q(1-x)``.

  In scanner order a quadratic is ``c + sum(a_i x_i) + sum(b_ij x_i x_j)``.
  Complement invariance is equivalent to

      2 a_i + sum_{j != i} b_ij = 0

  for every variable.  The constant equation then follows by summing these
  rows.  This exact symmetry is natural for product radices whose weights sum
  to zero modulo the modulus: complementing both words negates both residues
  and therefore preserves their product.
  """
  coefficient_count = variable_count * (variable_count + 1) // 2 + 1
  rows = np.zeros((variable_count, coefficient_count), dtype=np.float64)
  rows[np.arange(variable_count), np.arange(variable_count)] = 2
  column = variable_count
  for first in range(variable_count):
    for second in range(first + 1, variable_count):
      rows[first, column] = 1
      rows[second, column] = 1
      column += 1
  return rows


def normalize_integer_coefficients(coefficients: list[int]) -> list[int]:
  divisor = functools.reduce(math.gcd, map(abs, coefficients), 0)
  if divisor > 1:
    coefficients = [value // divisor for value in coefficients]
  return coefficients


def rationalize(coefficients: np.ndarray, denominator_limit: int = 4096):
  values = [
    Fraction(float(value)).limit_denominator(denominator_limit)
    for value in coefficients
  ]
  denominator = functools.reduce(
    math.lcm, (value.denominator for value in values), 1
  )
  if denominator > 10**9:
    return None
  return normalize_integer_coefficients([
    value.numerator * (denominator // value.denominator)
    for value in values
  ])


def certificate_within_bound(
    coefficients: list[int] | None, coefficient_bound: int
) -> bool:
  return (
    coefficients is not None
    and max(map(abs, coefficients), default=0) <= coefficient_bound
  )


def verify(
    features: np.ndarray,
    valid_rows: np.ndarray,
    groups: list[np.ndarray],
    coefficients: list[int],
) -> bool:
  energies = features @ np.asarray(coefficients, dtype=np.float64)
  valid_mask = np.zeros(len(features), dtype=bool)
  valid_mask[valid_rows] = True
  if np.any(energies[~valid_mask] < 1 - 1e-7):
    return False
  if np.any(energies[valid_mask] < -1e-7):
    return False
  return all(np.min(energies[group]) == 0 for group in groups)


def polish_coefficients(
    env,
    features: np.ndarray,
    valid_rows: np.ndarray,
    groups: list[np.ndarray],
    coefficients: list[int],
    coefficient_bound: int,
    timeout: float,
    seed: int,
    threads: int = 1,
    max_only: bool = False,
    stop_at: int | None = None,
):
  """Lexicographically reduce max |Q|, support size, then L1.

  This is the catalog's declared quality order after the basis (and hence
  variable count) has been fixed.  Representative selectors remain free, so
  this is a global polish rather than one tied to the first feasible witness
  chart.
  """
  if timeout <= 0:
    return coefficients, {
      "attempted": False,
      "improved": False,
      "max_abs_optimal": False,
      "support_optimal": False,
      "l1_optimal": False,
    }
  import gurobipy as gp
  from gurobipy import GRB

  valid_mask = np.zeros(len(features), dtype=bool)
  valid_mask[valid_rows] = True
  invalid_rows = np.flatnonzero(~valid_mask)
  model = gp.Model(env=env)
  model.Params.OutputFlag = 0
  model.Params.Presolve = 2
  model.Params.Threads = threads
  model.Params.Seed = seed
  model.Params.SoftMemLimit = 3.0
  # Selector big-M values scale as (#active features)*coefficient_bound and
  # become numerically dangerous for the large incumbents produced by
  # rational reconstruction.  Indicators below remove that amplification;
  # these settings make any remaining integer feasibility decisions strict.
  model.Params.NumericFocus = 3
  model.Params.IntegralityFocus = 1
  model.Params.ScaleFlag = 2
  model.Params.TimeLimit = timeout
  if stop_at is not None:
    model.Params.BestObjStop = stop_at
  q = model.addMVar(
    features.shape[1], lb=-coefficient_bound, ub=coefficient_bound,
    vtype=GRB.INTEGER, name="q",
  )
  maximum = model.addVar(lb=0, ub=coefficient_bound, vtype=GRB.INTEGER)
  model.addConstr(q <= maximum)
  model.addConstr(q >= -maximum)
  model.addMConstr(
    features[invalid_rows], q, GRB.GREATER_EQUAL,
    np.ones(len(invalid_rows), dtype=np.float64),
  )
  model.addMConstr(
    features[valid_rows], q, GRB.GREATER_EQUAL,
    np.zeros(len(valid_rows), dtype=np.float64),
  )
  singleton_rows = np.asarray(
    [int(group[0]) for group in groups if len(group) == 1], dtype=np.int64
  )
  ambiguous_groups = [group for group in groups if len(group) > 1]
  if len(singleton_rows):
    # A singleton fiber has no representative decision: its only raw word
    # must be a zero.  Eliminating these forced binary selectors is exact and
    # is particularly valuable for injective radix pairs (where it removes
    # every selector from the coefficient model).
    model.addMConstr(
      features[singleton_rows], q, GRB.EQUAL,
      np.zeros(len(singleton_rows), dtype=np.float64),
    )
  selectors = None
  selector_rows = np.empty(0, dtype=np.int64)
  if ambiguous_groups:
    selector_rows = np.concatenate(ambiguous_groups)
    selectors = model.addMVar(
      len(selector_rows), vtype=GRB.BINARY, name="representative"
    )
    valid_positions = {
      int(row): position for position, row in enumerate(selector_rows)
    }
    for position, row in enumerate(selector_rows):
      model.addGenConstrIndicator(
        selectors[position], True,
        features[int(row)] @ q == 0.0,
        name=f"zero_representative_{position}",
      )
    for group in ambiguous_groups:
      positions = [valid_positions[int(row)] for row in group]
      # Exactly one marked representative has the same projection onto q as
      # "at least one", but avoids symmetric selector subsets when a QUBO has
      # several zero rows in a semantic fiber.
      model.addConstr(selectors[positions].sum() == 1)

  q.Start = np.asarray(coefficients, dtype=np.float64)
  initial_energies = features[valid_rows] @ np.asarray(
    coefficients, dtype=np.float64
  )
  if selectors is not None:
    selector_energies = features[selector_rows] @ np.asarray(
      coefficients, dtype=np.float64
    )
    selector_start = np.zeros(len(selector_rows), dtype=np.float64)
    for group in ambiguous_groups:
      zero_positions = [
        valid_positions[int(row)] for row in group
        if selector_energies[valid_positions[int(row)]] == 0
      ]
      if zero_positions:
        selector_start[zero_positions[0]] = 1.0
    selectors.Start = selector_start
  model.setObjective(maximum, GRB.MINIMIZE)
  best = coefficients
  initial_quality = (
    max(map(abs, coefficients)),
    sum(value != 0 for value in coefficients),
    sum(map(abs, coefficients)),
  )
  metadata = {
    "attempted": True,
    "improved": False,
    "max_abs_optimal": False,
    "support_optimal": False,
    "l1_optimal": False,
  }
  try:
    model.optimize()
    metadata["max_stage_status"] = int(model.Status)
    metadata["max_stage_solution_count"] = int(model.SolCount)
    metadata["max_abs_optimal"] = model.Status == GRB.OPTIMAL
    if model.SolCount:
      candidate = normalize_integer_coefficients(
        [int(round(value)) for value in q.X]
      )
      if verify(features, valid_rows, groups, candidate):
        best = candidate
      if max_only:
        final_quality = (
          max(map(abs, best)),
          sum(value != 0 for value in best),
          sum(map(abs, best)),
        )
        metadata["improved"] = final_quality < initial_quality
        return best, metadata
      best_maximum = max(map(abs, best))
      model.addConstr(maximum <= best_maximum)
      support = model.addMVar(
        features.shape[1], vtype=GRB.BINARY, name="support_q"
      )
      model.addConstr(q <= best_maximum * support)
      model.addConstr(q >= -best_maximum * support)
      q.Start = np.asarray(best, dtype=np.float64)
      model.Params.TimeLimit = timeout
      model.setObjective(support.sum(), GRB.MINIMIZE)
      model.optimize()
      metadata["support_optimal"] = model.Status == GRB.OPTIMAL
      if model.SolCount:
        candidate = normalize_integer_coefficients(
          [int(round(value)) for value in q.X]
        )
        if verify(features, valid_rows, groups, candidate):
          best = candidate
      best_maximum = max(map(abs, best))
      model.addConstr(maximum <= best_maximum)
      best_support = sum(value != 0 for value in best)
      model.addConstr(support.sum() <= best_support)
      absolute = model.addMVar(
        features.shape[1], lb=0, vtype=GRB.CONTINUOUS, name="abs_q"
      )
      model.addConstr(absolute >= q)
      model.addConstr(absolute >= -q)
      q.Start = np.asarray(best, dtype=np.float64)
      model.Params.TimeLimit = timeout
      model.setObjective(absolute.sum(), GRB.MINIMIZE)
      model.optimize()
      metadata["l1_optimal"] = model.Status == GRB.OPTIMAL
      if model.SolCount:
        candidate = normalize_integer_coefficients(
          [int(round(value)) for value in q.X]
        )
        if verify(features, valid_rows, groups, candidate):
          best = candidate
  finally:
    model.dispose()
  final_quality = (
    max(map(abs, best)),
    sum(value != 0 for value in best),
    sum(map(abs, best)),
  )
  metadata["improved"] = final_quality < initial_quality
  return best, metadata


def relation_rows(
    modulus: int,
    left_basis: tuple[int, ...],
    right_basis: tuple[int, ...],
    mode: str,
    target: int,
    bits: np.ndarray,
):
  left_width = len(left_basis)
  left = bits[:, :left_width] @ np.asarray(left_basis, dtype=np.int64)
  right = bits[:, left_width:] @ np.asarray(right_basis, dtype=np.int64)
  left %= modulus
  right %= modulus
  if mode == "product":
    valid_mask = left * right % modulus == target % modulus
    semantics = zip(left[valid_mask], right[valid_mask])
  else:
    valid_mask = left * left % modulus == right
    semantics = zip(left[valid_mask], right[valid_mask])
  valid_rows = np.flatnonzero(valid_mask)
  grouped = defaultdict(list)
  for row, semantic in zip(valid_rows, semantics):
    grouped[tuple(map(int, semantic))].append(int(row))
  groups = [np.asarray(rows, dtype=np.int64) for rows in grouped.values()]
  return valid_rows, groups


def solve_pair(
    env,
    features: np.ndarray,
    valid_rows: np.ndarray,
    groups: list[np.ndarray],
    coefficient_bound: int,
    relaxation_timeout: float,
    integer_timeout: float,
    rounding_trials: int,
    rounding_timeout: float,
    separation_batch: int,
    seed: int,
    complement_invariant_energy: bool,
):
  import gurobipy as gp
  from gurobipy import GRB

  row_count, coefficient_count = features.shape
  valid_mask = np.zeros(row_count, dtype=bool)
  valid_mask[valid_rows] = True
  invalid_rows = np.flatnonzero(~valid_mask)
  if not groups:
    return "invalid_relation", None, 0, 0.0
  constraint_valid_rows = valid_rows
  constraint_invalid_rows = invalid_rows
  selector_groups = groups
  if complement_invariant_energy:
    complement_mask = row_count - 1
    constraint_valid_rows = valid_rows[
      valid_rows < complement_mask - valid_rows
    ]
    constraint_invalid_rows = invalid_rows[
      invalid_rows < complement_mask - invalid_rows
    ]
    selector_groups = [
      group for group in groups
      if int(np.min(group)) < complement_mask - int(np.max(group))
    ]
  singleton_rows = np.asarray(
    [int(group[0]) for group in selector_groups if len(group) == 1],
    dtype=np.int64,
  )
  ambiguous_groups = [group for group in selector_groups if len(group) > 1]
  selector_rows = (
    np.concatenate(ambiguous_groups)
    if ambiguous_groups else np.empty(0, dtype=np.int64)
  )
  initial_count = (
    len(constraint_invalid_rows) if separation_batch <= 0
    else min(separation_batch, len(constraint_invalid_rows))
  )
  initial_positions = np.linspace(
    0, len(constraint_invalid_rows) - 1, initial_count, dtype=np.int64
  ) if initial_count else np.empty(0, dtype=np.int64)
  active_rows = set(map(int, constraint_invalid_rows[initial_positions]))
  started = time.monotonic()

  def build(integer: bool, timeout: float):
    model = gp.Model(env=env)
    model.Params.OutputFlag = 0
    model.Params.Presolve = 2
    model.Params.Threads = 1
    model.Params.TimeLimit = timeout
    model.Params.Seed = seed
    if integer:
      model.Params.MIPFocus = 1
      model.Params.IntegralityFocus = 1
      model.Params.SolutionLimit = 1
    q = model.addMVar(
      coefficient_count,
      lb=-coefficient_bound,
      ub=coefficient_bound,
      vtype=GRB.INTEGER if integer else GRB.CONTINUOUS,
      name="q",
    )
    if complement_invariant_energy:
      invariant_rows = complement_invariant_equalities(
        int(round((math.sqrt(8 * coefficient_count - 7) - 1) / 2))
      )
      model.addMConstr(
        invariant_rows, q, GRB.EQUAL,
        np.zeros(len(invariant_rows), dtype=np.float64),
      )
    model.addMConstr(
      features[constraint_valid_rows], q, GRB.GREATER_EQUAL,
      np.zeros(len(constraint_valid_rows), dtype=np.float64),
    )
    if len(singleton_rows):
      model.addMConstr(
        features[singleton_rows], q, GRB.EQUAL,
        np.zeros(len(singleton_rows), dtype=np.float64),
      )
    if integer:
      if ambiguous_groups:
        energy_bounds = (
          np.count_nonzero(features[selector_rows], axis=1) * coefficient_bound
        ).astype(np.float64)
        valid_positions = {
          int(row): position for position, row in enumerate(selector_rows)
        }
        selectors = model.addMVar(
          len(selector_rows), vtype=GRB.BINARY, name="representative"
        )
        model.addConstr(
          features[selector_rows] @ q + energy_bounds * selectors
          <= energy_bounds
        )
        for group in ambiguous_groups:
          positions = [valid_positions[int(row)] for row in group]
          model.addConstr(selectors[positions].sum() == 1)
    else:
      # Projection of the continuous selector relaxation.  If z_i can select
      # a zero row, E_i <= U_i(1-z_i) and sum(z_i)>=1 eliminate exactly to
      # sum(E_i/U_i)<=|G|-1.  This is necessary (unlike the tempting but false
      # unscaled sum(E_i)<=|G|-1 shortcut) and uses no selector columns.
      if ambiguous_groups:
        energy_bounds = (
          np.count_nonzero(features[selector_rows], axis=1) * coefficient_bound
        ).astype(np.float64)
        valid_positions = {
          int(row): position for position, row in enumerate(selector_rows)
        }
      for group in ambiguous_groups:
        positions = np.asarray(
          [valid_positions[int(row)] for row in group], dtype=np.int64
        )
        normalized = features[group] / energy_bounds[positions, None]
        model.addConstr((normalized @ q).sum() <= len(group) - 1)
    if active_rows:
      rows = np.fromiter(sorted(active_rows), dtype=np.int64)
      model.addMConstr(
        features[rows], q, GRB.GREATER_EQUAL,
        np.ones(len(rows), dtype=np.float64),
      )
    if integer:
      model.setObjective(0.0, GRB.MINIMIZE)
    else:
      # Among relaxation-feasible points, prefer energy concentrated away
      # from valid fibers.  This often lands directly on zeros and gives a
      # much better representative rounding signal than an arbitrary LP
      # vertex, without changing relaxation feasibility.
      total_valid_features = features[constraint_valid_rows].sum(axis=0)
      model.setObjective(total_valid_features @ q, GRB.MINIMIZE)
    return model, q

  def separate(integer: bool, timeout: float):
    nonlocal active_rows
    model, q = build(integer, timeout)
    deadline = time.monotonic() + timeout
    rounds = 0
    try:
      while True:
        remaining = deadline - time.monotonic()
        if remaining <= 0:
          return "timeout", None, rounds
        model.Params.TimeLimit = remaining
        model.optimize()
        if model.Status == GRB.INFEASIBLE:
          return "unsat", None, rounds
        if not model.SolCount:
          return "timeout", None, rounds
        raw = np.asarray(q.X, dtype=np.float64)
        if integer:
          coefficients = normalize_integer_coefficients(
            [int(round(value)) for value in raw]
          )
        else:
          coefficients = rationalize(raw)
        # Rationalizing a continuous solution may multiply through a common
        # denominator.  The resulting exact integer certificate is useful
        # only if it still lies inside the declared coefficient box; otherwise
        # this LP point is merely a relaxation survivor and integer mode must
        # decide the bounded question.
        if (
            certificate_within_bound(coefficients, coefficient_bound)
            and verify(features, valid_rows, groups, coefficients)
        ):
          return "sat", coefficients, rounds

        energies = features[constraint_invalid_rows] @ raw
        violating = constraint_invalid_rows[energies < 1 - 1e-8]
        new_rows = [int(row) for row in violating if int(row) not in active_rows]
        if not new_rows:
          # The relaxation satisfies all separated inequalities but does not
          # rationalize to an exact zero in every fiber.  This is a legitimate
          # relaxation survivor, so integer mode must decide it.
          return "survivor", raw, rounds
        deficits = 1.0 - features[new_rows] @ raw
        count = (
          len(new_rows) if separation_batch <= 0
          else min(separation_batch, len(new_rows))
        )
        selected = np.asarray(new_rows, dtype=np.int64)[
          np.argpartition(deficits, len(new_rows) - count)[-count:]
        ]
        active_rows.update(map(int, selected))
        model.addMConstr(
          features[selected], q, GRB.GREATER_EQUAL,
          np.ones(len(selected), dtype=np.float64),
        )
        rounds += 1
    finally:
      model.dispose()

  relaxation_status, coefficients, relaxation_rounds = separate(
    False, relaxation_timeout
  )
  if relaxation_status in {"unsat", "sat"}:
    return (
      "relaxation_" + relaxation_status
      if relaxation_status != "sat" else "sat",
      coefficients,
      relaxation_rounds,
      time.monotonic() - started,
    )
  if (
      relaxation_status == "survivor"
      and coefficients is not None
      and rounding_trials > 0
      and rounding_timeout > 0
  ):
    raw = np.asarray(coefficients, dtype=np.float64)
    energies = features @ raw
    valid_energy_bounds = (
      np.count_nonzero(features, axis=1) * coefficient_bound
    ).astype(np.float64)

    def representative_rows(trial: int) -> np.ndarray:
      chosen = []
      for group_index, group in enumerate(selector_groups):
        if trial == 0:
          score = energies[group] / valid_energy_bounds[group]
        elif trial == 1:
          score = energies[group]
        elif trial == 2:
          score = energies[group] + 1e-9 * np.asarray(group)
        elif trial == 3:
          score = energies[group] - 1e-9 * np.asarray(group)
        else:
          # Deterministic jitter explores ties and near-ties without making
          # the resumable scan depend on process scheduling.
          jitter = np.asarray([
            ((int(row) * 1103515245 + (trial + seed) * 12345
              + group_index * 2654435761) & 0xFFFFFFFF) / 2**32
            for row in group
          ])
          scale = max(float(np.ptp(energies[group])), 1.0)
          score = energies[group] + (0.02 * scale) * jitter
        chosen.append(int(group[int(np.argmin(score))]))
      return np.asarray(chosen, dtype=np.int64)

    for trial in range(rounding_trials):
      fixed = gp.Model(env=env)
      fixed.Params.OutputFlag = 0
      fixed.Params.Presolve = 2
      fixed.Params.Threads = 1
      fixed.Params.TimeLimit = rounding_timeout
      fixed_q = fixed.addMVar(
        coefficient_count, lb=-coefficient_bound, ub=coefficient_bound,
        vtype=GRB.CONTINUOUS, name="q",
      )
      fixed.addMConstr(
        features[constraint_valid_rows], fixed_q, GRB.GREATER_EQUAL,
        np.zeros(len(constraint_valid_rows), dtype=np.float64),
      )
      fixed.addMConstr(
        features[constraint_invalid_rows], fixed_q, GRB.GREATER_EQUAL,
        np.ones(len(constraint_invalid_rows), dtype=np.float64),
      )
      representatives = representative_rows(trial)
      fixed.addMConstr(
        features[representatives], fixed_q, GRB.EQUAL,
        np.zeros(len(representatives), dtype=np.float64),
      )
      fixed.setObjective(0.0, GRB.MINIMIZE)
      try:
        fixed.optimize()
        if fixed.SolCount:
          candidate = rationalize(np.asarray(fixed_q.X, dtype=np.float64))
          if (
              certificate_within_bound(candidate, coefficient_bound)
              and verify(features, valid_rows, groups, candidate)
          ):
            return (
              "sat", candidate, relaxation_rounds,
              time.monotonic() - started,
            )
      finally:
        fixed.dispose()
  if integer_timeout <= 0:
    return (
      "relaxation_survivor"
      if relaxation_status == "survivor" else "relaxation_timeout",
      None,
      relaxation_rounds,
      time.monotonic() - started,
    )
  # A relaxation timeout proves nothing.  Preserve any separated invalid
  # rows it found and let the exact integer model decide the pair.  Treating
  # this as a terminal status silently made an "exhaustive" scan incomplete
  # precisely on its hardest (and therefore most interesting) candidates.
  integer_status, coefficients, integer_rounds = separate(
    True, integer_timeout
  )
  return (
    "bounded_unsat" if integer_status == "unsat" else integer_status,
    coefficients,
    relaxation_rounds + integer_rounds,
    time.monotonic() - started,
  )


def pair_iterator(
    left_bases, right_bases, symmetric: bool, diagonal_only: bool = False,
):
  if diagonal_only:
    if not symmetric:
      raise ValueError("diagonal-only scan requires one shared basis family")
    for index, basis in enumerate(left_bases):
      yield index, index, basis, basis
    return
  if symmetric:
    for left_index, left in enumerate(left_bases):
      for right_index in range(left_index, len(right_bases)):
        yield left_index, right_index, left, right_bases[right_index]
  else:
    for left_index, left in enumerate(left_bases):
      for right_index, right in enumerate(right_bases):
        yield left_index, right_index, left, right


def save_summary(path: Path, payload: dict) -> None:
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--mode", choices=("product", "square"), default="product")
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument(
    "--allow-unit-equivalent-target", action="store_true",
    help=("permit a redundant noncanonical product target for a controlled "
          "diagnostic; normal catalog campaigns must omit this flag"),
  )
  parser.add_argument(
    "--width", type=int,
    help="left/input width (and right width unless --right-width is given)",
  )
  parser.add_argument("--basis-file", type=Path)
  parser.add_argument("--right-width", type=int)
  parser.add_argument("--right-basis-file", type=Path)
  parser.add_argument(
    "--right-basis-family",
    choices=("same", "complete-all", "boundary", "modular-cover"),
    default="same",
    help=("right/output family; modular-cover enumerates bases covering the "
          "participating product residues or, in square mode, the quadratic "
          "residues"),
  )
  parser.add_argument(
    "--basis-family", choices=("complete-all", "boundary", "modular-cover"),
    default="complete-all",
    help=("complete-all scans every gap-free non-wrapping cover emitted by "
          "find_valid_bases; boundary restricts totals to p-1+offset; "
          "modular-cover enumerates every basis covering only the operand "
          "residues that participate in the requested relation"),
  )
  parser.add_argument(
    "--boundary-offsets", type=parse_integer_tuple, default=(0, 1),
  )
  parser.add_argument("--coefficient-bound", type=int, default=1_048_576)
  parser.add_argument("--relaxation-timeout", type=float, default=2.0)
  parser.add_argument("--integer-timeout", type=float, default=10.0)
  parser.add_argument("--rounding-trials", type=int, default=8)
  parser.add_argument("--rounding-timeout", type=float, default=0.5)
  parser.add_argument("--polish-timeout", type=float, default=5.0)
  parser.add_argument(
    "--separation-batch", type=int, default=0,
    help="invalid cuts per round; zero builds the complete eager model",
  )
  parser.add_argument("--shards", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument(
    "--diagonal-only", action="store_true",
    help="with one shared basis family, test only L=R instead of all pairs",
  )
  parser.add_argument("--start-index", type=int, default=0)
  parser.add_argument("--stop-index", type=int)
  parser.add_argument("--checkpoint-every", type=int, default=100)
  parser.add_argument("--resume", action="store_true")
  parser.add_argument(
    "--stop-file", type=Path,
    help=(
      "shared sentinel for existence-first sharded scans; each shard stops "
      "before its next pair once any shard publishes a verified SAT record"
    ),
  )
  parser.add_argument(
    "--retry-statuses", type=parse_string_tuple, default=(),
    help="on resume, re-solve outcomes having one of these statuses",
  )
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument(
    "--complement-invariant-energy", action="store_true",
    help=(
      "restrict Q(x)=Q(1-x); valid for product radices whose weights "
      "sum to zero modulo the modulus"
    ),
  )
  parser.add_argument("--output-prefix", type=Path, required=True)
  args = parser.parse_args()
  if args.modulus < 2:
    parser.error("modulus must be at least 2")
  if args.mode == "product" and not args.allow_unit_equivalent_target:
    reduced_target = args.target % args.modulus
    canonical_target = canonical_product_target(args.modulus, reduced_target)
    if reduced_target != canonical_target:
      parser.error(
        f"target {reduced_target} is unit-equivalent to canonical target "
        f"{canonical_target}; scan the canonical class instead (or use "
        "--allow-unit-equivalent-target for a controlled diagnostic)"
      )
  if args.shards <= 0 or not 0 <= args.shard_index < args.shards:
    parser.error("invalid shard selection")
  if args.relaxation_timeout <= 0 or args.integer_timeout < 0:
    parser.error("relaxation timeout must be positive; integer timeout nonnegative")
  if args.rounding_trials < 0 or args.rounding_timeout < 0:
    parser.error("rounding limits must be nonnegative")
  operand_cover = None
  if args.mode == "product":
    # ax=k (mod n) is solvable exactly when gcd(a,n) divides k.  For a
    # non-unit composite target, requiring a radix to encode every residue is
    # unnecessarily restrictive and misses compact wrapped bases.
    reduced_target = args.target % args.modulus
    operand_cover = {
      residue for residue in range(args.modulus)
      if reduced_target % math.gcd(residue, args.modulus) == 0
    }
  width = args.width or (args.modulus - 1).bit_length()
  left_bases = parse_basis_list(
    args.basis_file, args.modulus, width, args.basis_family,
    args.boundary_offsets, operand_cover,
  )
  if args.basis_file is not None:
    inferred_width = uniform_basis_width(left_bases, "left")
    if args.width is not None and args.width != inferred_width:
      parser.error(
        f"--width={args.width} disagrees with left basis-file width "
        f"{inferred_width}"
      )
    width = inferred_width
  right_width = args.right_width or width
  if args.right_basis_file is not None:
    right_bases = parse_basis_list(
      args.right_basis_file, args.modulus, right_width, "complete-all",
      args.boundary_offsets, operand_cover,
    )
    inferred_right_width = uniform_basis_width(right_bases, "right")
    if (
        args.right_width is not None
        and args.right_width != inferred_right_width
    ):
      parser.error(
        f"--right-width={args.right_width} disagrees with right "
        f"basis-file width {inferred_right_width}"
      )
    right_width = inferred_right_width
  elif args.right_basis_family == "same":
    if right_width != width:
      parser.error("--right-width requires an explicit right-basis-family")
    right_bases = left_bases
  elif args.right_basis_family == "modular-cover":
    if args.mode == "square":
      right_bases = square_output_bases(
        args.modulus, right_width, args.right_basis_family
      )
    else:
      right_bases = parse_basis_list(
        None, args.modulus, right_width, "modular-cover",
        args.boundary_offsets, operand_cover,
      )
  else:
    right_bases = parse_basis_list(
      None, args.modulus, right_width, args.right_basis_family,
      args.boundary_offsets, operand_cover,
    )
  symmetric = (
    args.mode == "product" and right_bases == left_bases
  )
  if args.diagonal_only and not symmetric:
    parser.error("--diagonal-only requires a symmetric product basis family")
  if args.complement_invariant_energy:
    if args.mode != "product" or any(
        sum(basis) % args.modulus
        for basis in (*left_bases, *right_bases)
    ):
      parser.error(
        "complement-invariant energy requires product radices summing to "
        "zero modulo the modulus"
      )
  pair_count = (
    len(left_bases) if args.diagonal_only else
    len(left_bases) * (len(left_bases) + 1) // 2
    if symmetric else len(left_bases) * len(right_bases)
  )
  variable_count = width + right_width
  words = np.arange(1 << variable_count, dtype=np.uint64)
  shifts = np.arange(variable_count, dtype=np.uint64)
  bits = ((words[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  features = qubo_features(bits)

  jsonl_path = args.output_prefix.with_suffix(".jsonl")
  text_path = args.output_prefix.with_suffix(".txt")
  summary_path = args.output_prefix.with_suffix(".summary.json")
  args.output_prefix.parent.mkdir(parents=True, exist_ok=True)
  counts = Counter()
  status_by_index: dict[int, str] = {}
  last_index = args.start_index - 1
  if args.resume and jsonl_path.exists():
    for line in jsonl_path.read_text(encoding="utf-8").splitlines():
      try:
        previous = json.loads(line)
        status_by_index[int(previous["pair_index"])] = previous["status"]
      except (KeyError, TypeError, ValueError, json.JSONDecodeError):
        continue
    counts.update(status_by_index.values())
  else:
    jsonl_path.write_text("", encoding="utf-8")
    text_path.write_text("", encoding="utf-8")

  try:
    import gurobipy as gp
    env = gp.Env(empty=True)
    env.setParam("OutputFlag", 0)
    env.start()
  except ImportError as error:
    raise SystemExit("gurobipy is required for this scan") from error

  started = time.monotonic()
  processed = 0
  stopped_after_shared_sat = False
  try:
    for pair_index, item in enumerate(
        pair_iterator(
          left_bases, right_bases, symmetric, args.diagonal_only,
        )
    ):
      if args.stop_file is not None and args.stop_file.exists():
        stopped_after_shared_sat = True
        break
      if pair_index < args.start_index:
        continue
      if args.stop_index is not None and pair_index >= args.stop_index:
        break
      if pair_index % args.shards != args.shard_index:
        continue
      previous_status = status_by_index.get(pair_index)
      if previous_status is not None and previous_status not in args.retry_statuses:
        continue
      left_index, right_index, left_basis, right_basis = item
      valid_rows, groups = relation_rows(
        args.modulus, left_basis, right_basis, args.mode,
        args.target, bits,
      )
      if (
          args.mode == "product" and args.target % args.modulus == 0
          and is_prime(args.modulus)
      ):
        coefficients = direct_prime_zero_coefficients(
          len(left_basis), len(right_basis)
        )
        if not verify(features, valid_rows, groups, coefficients):
          raise AssertionError("direct prime-zero QUBO failed verification")
        status, rounds, seconds = "sat", 0, 0.0
      else:
        status, coefficients, rounds, seconds = solve_pair(
          env, features, valid_rows, groups,
          args.coefficient_bound, args.relaxation_timeout,
          args.integer_timeout, args.rounding_trials, args.rounding_timeout,
          args.separation_batch,
          args.seed + pair_index,
          args.complement_invariant_energy,
        )
      if previous_status is not None:
        counts[previous_status] -= 1
      counts[status] += 1
      status_by_index[pair_index] = status
      processed += 1
      last_index = pair_index
      record = {
        "semantic_model": "singleton-exact-fiber-selector-relaxation-v3",
        "modulus": args.modulus,
        "mode": args.mode,
        "target": args.target if args.mode == "product" else None,
        "status": status,
        "coefficient_bound": args.coefficient_bound,
        "width": width,
        "right_width": right_width,
        "basis_family": args.basis_family,
      "right_basis_family": args.right_basis_family,
      "diagonal_only": args.diagonal_only,
        "boundary_offsets": args.boundary_offsets,
        "pair_index": pair_index,
        "left_index": left_index,
        "right_index": right_index,
        "left_basis": left_basis,
        "right_basis": right_basis,
        "semantic_fibers": len(groups),
        "singleton_fibers": sum(len(group) == 1 for group in groups),
        "ambiguous_fibers": sum(len(group) > 1 for group in groups),
        "representative_binary_count": sum(
          len(group) for group in groups if len(group) > 1
        ),
        "rounds": rounds,
        "seconds": seconds,
        "swap_equivalent": (
          args.mode == "product"
          and (not symmetric or left_index != right_index)
        ),
        "canonicalized_swap": symmetric,
        "complement_invariant_energy": args.complement_invariant_energy,
      }
      if status == "sat":
        coefficients, polish = polish_coefficients(
          env, features, valid_rows, groups, coefficients,
          args.coefficient_bound, args.polish_timeout,
          args.seed + pair_index,
        )
        record.update({
          "coefficients": coefficients,
          "max_abs_coefficient": max(map(abs, coefficients)),
          "nonzero_coefficients": sum(value != 0 for value in coefficients),
          "coefficient_l1": sum(map(abs, coefficients)),
          "polished": polish["attempted"],
          "polish": polish,
        })
        relation = (
          f"k={args.target}" if args.mode == "product" else "square"
        )
        with text_path.open("a", encoding="utf-8") as stream:
          stream.write(
            f"mod {args.modulus} {relation}: L={left_basis} R={right_basis} "
            f"maxQ={record['max_abs_coefficient']} "
            f"nnz={record['nonzero_coefficients']}\n"
          )
      with jsonl_path.open("a", encoding="utf-8") as stream:
        stream.write(json.dumps(record) + "\n")
        stream.flush()
      if status == "sat" and args.stop_file is not None:
        args.stop_file.parent.mkdir(parents=True, exist_ok=True)
        try:
          with args.stop_file.open("x", encoding="utf-8") as stream:
            json.dump({
              "format": "cryptoqubo.first-sat-sentinel.v1",
              "output_prefix": str(args.output_prefix),
              "pair_index": pair_index,
              "left_basis": left_basis,
              "right_basis": right_basis,
              "max_abs_coefficient": record["max_abs_coefficient"],
            }, stream)
            stream.write("\n")
        except FileExistsError:
          pass
      if processed % args.checkpoint_every == 0:
        save_summary(summary_path, {
          "format": "cryptoqubo.modular-basis-pair-scan.v1",
          "semantic_model": "singleton-exact-fiber-selector-relaxation-v3",
          "complete": False,
          "modulus": args.modulus,
          "mode": args.mode,
          "target": args.target if args.mode == "product" else None,
          "width": width,
          "basis_family": args.basis_family,
          "boundary_offsets": args.boundary_offsets,
          "basis_count": len(left_bases),
          "right_width": right_width,
          "right_basis_count": len(right_bases),
          "pair_count": pair_count,
          "coefficient_bound": args.coefficient_bound,
          "right_basis_family": args.right_basis_family,
          "shards": args.shards,
          "shard_index": args.shard_index,
          "last_pair_index": last_index,
          "processed": len(status_by_index),
          "successes": counts["sat"],
          "status_counts": dict(sorted(counts.items())),
          "elapsed_seconds": time.monotonic() - started,
        })
  finally:
    env.dispose()

  save_summary(summary_path, {
    "format": "cryptoqubo.modular-basis-pair-scan.v1",
    "semantic_model": "singleton-exact-fiber-selector-relaxation-v3",
    "complete": True,
    "exhaustive": not stopped_after_shared_sat,
    "stopped_after_shared_sat": stopped_after_shared_sat,
    "fully_decided": not stopped_after_shared_sat and not any(
      counts[status] for status in (
        "timeout", "survivor", "relaxation_timeout", "relaxation_survivor"
      )
    ),
    "modulus": args.modulus,
    "mode": args.mode,
    "target": args.target if args.mode == "product" else None,
    "width": width,
    "basis_family": args.basis_family,
    "boundary_offsets": args.boundary_offsets,
    "basis_count": len(left_bases),
    "right_width": right_width,
    "right_basis_count": len(right_bases),
    "pair_count": pair_count,
    "coefficient_bound": args.coefficient_bound,
    "right_basis_family": args.right_basis_family,
    "shards": args.shards,
    "shard_index": args.shard_index,
    "last_pair_index": last_index,
    "processed": len(status_by_index),
    "successes": counts["sat"],
    "status_counts": dict(sorted(counts.items())),
    "elapsed_seconds": time.monotonic() - started,
  })
  print(summary_path.read_text(encoding="utf-8"))


if __name__ == "__main__":
  main()
