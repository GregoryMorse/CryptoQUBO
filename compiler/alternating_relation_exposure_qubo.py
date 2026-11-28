"""Alternating latent-codebook search for Boolean relation QUBOs.

Fixed-witness exposure is convex once one auxiliary label is selected for
every satisfying semantic row.  Selecting those labels is the non-convex
part.  This module alternates between the two:

* a continuous soft-margin QUBO LP for the current labels;
* exact minimum-energy label inference in every satisfying auxiliary fiber.

The codebook is therefore proposed by the QUBO's own Ising response fields.
Auxiliary coordinates may become dense, high-degree Boolean functions without
being named as products, carries, or circuit nodes in advance.
"""

from __future__ import annotations

from dataclasses import dataclass
import random
from time import perf_counter
from typing import Callable, Sequence

from .atom_qubo import _predicate_table, qubo_coefficient_count, qubo_features
from .global_exposure_qubo import (
  FixedWitnessQubo,
  _lifted_bits,
  synthesize_fixed_witness_qubo,
)

__all__ = [
  "AlternatingRelationQubo",
  "search_alternating_relation_qubo",
]


@dataclass(frozen=True)
class AlternatingRelationQubo:
  status: str
  input_count: int
  auxiliary_count: int
  encoding: FixedWitnessQubo | None
  auxiliary_truth_columns: tuple[tuple[int, ...], ...]
  iterations: int
  active_rows: int
  best_violation: float
  elapsed: float
  history: tuple[dict[str, int | float], ...]
  message: str


def _floating_energies(coefficients, bits):
  import numpy as np

  width = bits.shape[1]
  values = np.asarray(coefficients, dtype=np.float64)
  energies = np.full(bits.shape[0], values[0], dtype=np.float64)
  energies += bits @ values[1:1 + width]
  position = 1 + width
  for first in range(width):
    first_bits = bits[:, first]
    for second in range(first + 1, width):
      coefficient = values[position]
      if abs(coefficient) > 1e-14:
        energies += coefficient * first_bits * bits[:, second]
      position += 1
  return energies


def search_alternating_relation_qubo(
    predicate: Callable[..., bool] | Sequence[bool],
    input_count: int,
    auxiliary_count: int,
    *,
    initial_auxiliary_truth_columns: Sequence[
      Sequence[int | bool]
    ] | None = None,
    time_limit: float = 600,
    maximum_iterations: int = 100,
    initial_rows: int = 4096,
    separation_batch_size: int = 4096,
    separation_rounds_per_iteration: int = 2,
    perturb_groups: int = 4,
    top_k: int = 4,
    zero_semantic_label: int = 0,
    seed: int = 0,
    threads: int = 1,
    exactification_time_limit: float = 300,
    care_mask: Sequence[int | bool] | None = None,
    stable_separation: bool = False,
    fixed_auxiliary_prefix: int = 0,
    progress: Callable[[dict[str, int | float | str]], None] | None = None,
) -> AlternatingRelationQubo:
  """Search a latent auxiliary codebook by alternating LP and inference.

  When ``stable_separation`` is true, a codebook is not relabeled until the
  current LP satisfies every lifted-row lower bound.  This costs extra cut
  rounds but prevents an attractive seed from being replaced using response
  fields of a coefficient vector that is still globally invalid.

  ``fixed_auxiliary_prefix`` locks that many leading coordinates of the
  supplied initial codebook.  The remaining suffix is still inferred.  This
  is useful for recurrence discovery, where reusable state from a smaller
  exact tile must survive while only the transition state is learned.
  """

  if input_count < 1 or auxiliary_count < 1:
    raise ValueError("input and auxiliary counts must be positive")
  if not 0 <= fixed_auxiliary_prefix <= auxiliary_count:
    raise ValueError("fixed auxiliary prefix is outside 0..auxiliary_count")
  if fixed_auxiliary_prefix and initial_auxiliary_truth_columns is None:
    raise ValueError("a fixed auxiliary prefix requires initial columns")
  if min(
      time_limit,
      maximum_iterations,
      initial_rows,
      separation_batch_size,
      separation_rounds_per_iteration,
      perturb_groups,
      top_k,
      threads,
  ) <= 0:
    raise ValueError("search bounds must be positive")
  import gurobipy as gp
  from gurobipy import GRB
  import numpy as np

  table = _predicate_table(predicate, input_count)
  care = (
    tuple(True for _ in table)
    if care_mask is None else tuple(map(bool, care_mask))
  )
  if len(care) != len(table):
    raise ValueError("care mask must have 2**input_count rows")
  true_rows = tuple(
    index for index, valid in enumerate(table)
    if valid and care[index]
  )
  if not true_rows:
    raise ValueError("an empty relation needs no auxiliary codebook")
  fiber_size = 1 << auxiliary_count
  if not 0 <= zero_semantic_label < fiber_size:
    raise ValueError(
      "zero_semantic_label is outside the auxiliary fiber"
    )
  variable_count = input_count + auxiliary_count
  coefficient_count = qubo_coefficient_count(variable_count)
  bits = _lifted_bits(variable_count)
  true_lifted = np.repeat(
    np.asarray(care, dtype=bool) & np.asarray(table, dtype=bool), fiber_size
  )
  false_lifted = np.repeat(
    np.asarray(care, dtype=bool)
    & np.logical_not(np.asarray(table, dtype=bool)),
    fiber_size,
  )
  margins = false_lifted.astype(np.float64)
  generator = random.Random(seed)
  started = perf_counter()

  if initial_auxiliary_truth_columns is None:
    labels = {
      original: generator.randrange(fiber_size) for original in true_rows
    }
  else:
    columns = tuple(
      tuple(map(int, column))
      for column in initial_auxiliary_truth_columns
    )
    if len(columns) != auxiliary_count:
      raise ValueError(
        "initial columns must contain auxiliary_count coordinates"
      )
    if any(len(column) != 1 << input_count for column in columns):
      raise ValueError("an initial column has the wrong truth-table length")
    labels = {
      original: sum(
        column[original] << (auxiliary_count - 1 - coordinate)
        for coordinate, column in enumerate(columns)
      )
      for original in true_rows
    }
    del columns
  # Complementing any auxiliary is a QUBO-preserving variable change.
  free_bits = auxiliary_count - fixed_auxiliary_prefix
  free_mask = (1 << free_bits) - 1
  translation = (
    labels[true_rows[0]] ^ zero_semantic_label
  ) & free_mask
  labels = {
    original: label ^ translation for original, label in labels.items()
  }
  fixed_prefixes = {
    original: label >> free_bits for original, label in labels.items()
  }

  model = gp.Model("alternating-latent-relation-exposure")
  model.Params.OutputFlag = 0
  model.Params.Method = 1
  model.Params.LPWarmStart = 2
  model.Params.Presolve = 0
  model.Params.NumericFocus = 1
  model.Params.Threads = threads
  # Fixing every invalid lifted row above unit energy removes scale symmetry
  # without choosing an arbitrary coefficient anchor.  Relaxing only the
  # selected valid-fiber energies gives every codebook a meaningful score.
  # Separate per-fiber slacks prevent one unresolved row from masking progress
  # on all the others: zero is exact, while the constant-one QUBO scores one
  # for every satisfying semantic assignment.
  coefficients = tuple(
    model.addVar(lb=-GRB.INFINITY, name=f"q_{index}")
    for index in range(coefficient_count)
  )
  absolute = tuple(
    model.addVar(lb=0, name=f"aq_{index}")
    for index in range(coefficient_count)
  )
  for value, magnitude in zip(coefficients, absolute):
    model.addConstr(magnitude >= value)
    model.addConstr(magnitude >= -value)
  selected_slacks = tuple(
    model.addVar(
      lb=0,
      ub=coefficient_count + 1,
      name=f"selected_slack_{group}",
    )
    for group in range(len(true_rows))
  )
  model.setObjective(
    gp.quicksum(selected_slacks)
    + 1e-9 * gp.quicksum(absolute),
    GRB.MINIMIZE,
  )

  feature_cache: dict[int, tuple[int, ...]] = {}

  def features(row: int) -> tuple[int, ...]:
    if row not in feature_cache:
      feature_cache[row] = qubo_features(
        tuple(map(int, bits[row]))
      )
    return feature_cache[row]

  def expression(row: int):
    return gp.quicksum(
      feature * coefficient
      for feature, coefficient in zip(features(row), coefficients)
      if feature
    )

  lower_constraints: dict[int, object] = {}

  def add_lower(rows) -> None:
    for raw_row in rows:
      row = int(raw_row)
      if row in lower_constraints:
        continue
      lower_constraints[row] = model.addConstr(
        expression(row) >= int(false_lifted[row]),
        name=f"lower_{row}",
      )

  stride = max(1, len(bits) // initial_rows)
  add_lower(range(0, len(bits), stride))
  # Valid fibers are tiny compared with the lifted cube (2^a rows per true
  # semantic assignment).  Add all of them up front so label inference never
  # chases an auxiliary state that only looks attractive because its required
  # nonnegativity cut has not yet been generated.
  add_lower(np.flatnonzero(true_lifted))
  selected_constraints = []
  best_violation = float("inf")
  best_sum = float("inf")
  best_labels = dict(labels)
  history: list[dict[str, int | float]] = []
  seen: dict[tuple[int, ...], int] = {}
  termination_message = (
    "alternating latent-codebook search reached its bound"
  )

  try:
    for iteration in range(1, maximum_iterations + 1):
      remaining = time_limit - (perf_counter() - started)
      if remaining <= 0:
        break
      for constraint in selected_constraints:
        model.remove(constraint)
      model.update()
      selected_rows = tuple(
        (original << auxiliary_count) | labels[original]
        for original in true_rows
      )
      add_lower(selected_rows)
      selected_constraints = [
        model.addConstr(
          expression(row) <= selected_slacks[group],
          name=f"selected_{original}",
        )
        for group, (original, row) in enumerate(
          zip(true_rows, selected_rows)
        )
      ]
      model.update()

      energies = None
      global_gap = float("inf")
      separation_rounds = 0
      candidate_soft_zero = float("inf")
      candidate_soft_sum = float("inf")
      candidate_duals: tuple[float, ...] = ()
      candidate_objective = float("inf")
      candidate_l1 = float("inf")
      candidate_status = 0
      solver_stopped = False
      while True:
        remaining = time_limit - (perf_counter() - started)
        if remaining <= 0:
          break
        model.Params.TimeLimit = max(0.01, remaining)
        model.optimize()
        if model.SolCount == 0:
          termination_message = (
            f"Gurobi stopped with status {model.Status}"
          )
          solver_stopped = True
          break
        energies = _floating_energies(
          tuple(value.X for value in coefficients), bits
        )
        slack_values = tuple(
          float(slack.X) for slack in selected_slacks
        )
        candidate_soft_zero = max(slack_values, default=0.0)
        candidate_soft_sum = sum(slack_values)
        candidate_objective = float(model.ObjVal)
        candidate_l1 = sum(float(value.X) for value in absolute)
        candidate_status = int(model.Status)
        candidate_duals = tuple(
          abs(float(constraint.Pi))
          for constraint in selected_constraints
        )
        gaps = margins - energies
        global_gap = float(np.max(gaps))
        violating = np.flatnonzero(
          gaps > 1e-7
        )
        new_rows = [
          int(row) for row in violating
          if int(row) not in lower_constraints
        ]
        if not new_rows:
          break
        new_rows.sort(key=lambda row: gaps[row], reverse=True)
        add_lower(new_rows[:separation_batch_size])
        model.update()
        separation_rounds += 1
        if separation_rounds >= separation_rounds_per_iteration:
          break

      if solver_stopped or energies is None:
        break
      current_soft_zero = candidate_soft_zero
      current_soft_sum = candidate_soft_sum
      inferred = {}
      fiber_minima = {}
      for original in true_rows:
        start = original << auxiliary_count
        fiber = energies[start:start + fiber_size]
        allowed_start = fixed_prefixes[original] << free_bits
        allowed_stop = allowed_start + (1 << free_bits)
        minimum_label = allowed_start + int(
          np.argmin(fiber[allowed_start:allowed_stop])
        )
        current_label = labels[original]
        label = (
          current_label
          if float(fiber[current_label])
          <= float(fiber[minimum_label]) + 1e-7
          else minimum_label
        )
        inferred[original] = label
        fiber_minima[original] = float(fiber[label])
      duals = candidate_duals
      maximum_minimum_energy = max(fiber_minima.values())
      sum_minimum_energy = sum(fiber_minima.values())
      inferred_score_max = max(
        max(0.0, value) for value in fiber_minima.values()
      )
      inferred_score_sum = sum(
        max(0.0, value) for value in fiber_minima.values()
      )
      record = {
        "iteration": iteration,
        "soft_zero": current_soft_zero,
        "soft_zero_sum": current_soft_sum,
        "invalid_margin": 1.0,
        "objective": candidate_objective,
        "coefficient_l1": candidate_l1,
        "solver_status": candidate_status,
        "maximum_minimum_energy": maximum_minimum_energy,
        "sum_minimum_energy": sum_minimum_energy,
        "inferred_score_max": inferred_score_max,
        "inferred_score_sum": inferred_score_sum,
        "global_gap": global_gap,
        "separation_rounds": separation_rounds,
        "active_rows": len(lower_constraints),
        "changed_labels": sum(
          inferred[original] != labels[original]
          for original in true_rows
        ),
        "minimum_fiber_energy": min(fiber_minima.values()),
        "maximum_witness_dual": max(duals, default=0.0),
        "relabel_deferred": int(stable_separation and global_gap > 1e-7),
      }
      history.append(record)
      if progress is not None:
        progress({"event": "alternating-iteration", **record})
      if global_gap <= 1e-7:
        if (
            inferred_score_sum,
            inferred_score_max,
        ) < (
            best_violation,
            best_sum,
        ):
          best_violation = inferred_score_sum
          best_sum = inferred_score_max
          best_labels = dict(inferred)

      if (
          maximum_minimum_energy <= 1e-7
          and global_gap <= 1e-7
      ):
        columns = tuple(
          tuple(
            (
              inferred[original]
              >> (auxiliary_count - 1 - coordinate)
            ) & 1
            if original in labels else 0
            for original in range(1 << input_count)
          )
          for coordinate in range(auxiliary_count)
        )
        remaining = time_limit - (perf_counter() - started)
        exact = synthesize_fixed_witness_qubo(
          table,
          input_count,
          columns,
          time_limit=max(
            0.01, min(exactification_time_limit, remaining)
          ),
          maximum_iterations=2000,
          cut_batch_size=separation_batch_size,
          care_mask=care,
        )
        if exact.status == "sat":
          return AlternatingRelationQubo(
            "sat",
            input_count,
            auxiliary_count,
            exact,
            columns,
            iteration,
            len(lower_constraints),
            maximum_minimum_energy,
            perf_counter() - started,
            tuple(history),
            "alternating LP found and exactified a latent codebook",
          )

      next_labels = (
        dict(labels)
        if stable_separation and global_gap > 1e-7
        else inferred
      )
      state = tuple(next_labels[row] for row in true_rows)
      seen[state] = seen.get(state, 0) + 1
      if (
          separation_rounds == 0
          and (next_labels == labels or seen[state] > 2)
      ):
        ranked_groups = sorted(
          range(len(true_rows)),
          key=lambda group: (
            duals[group],
            -fiber_minima[true_rows[group]],
          ),
          reverse=True,
        )
        next_labels = dict(inferred)
        for group in ranked_groups[:perturb_groups]:
          original = true_rows[group]
          start = original << auxiliary_count
          ranked_labels = sorted(
            range(
              fixed_prefixes[original] << free_bits,
              (fixed_prefixes[original] + 1) << free_bits,
            ),
            key=lambda label: (
              float(energies[start + label]),
              label.bit_count(),
              label,
            ),
          )
          alternatives = [
            label for label in ranked_labels
            if label != inferred[original]
          ]
          if alternatives:
            next_labels[original] = alternatives[
              generator.randrange(min(top_k, len(alternatives)))
            ]
      translation = (
        next_labels[true_rows[0]] ^ zero_semantic_label
      ) & free_mask
      labels = {
        original: label ^ translation
        for original, label in next_labels.items()
      }
  finally:
    model.dispose()

  columns = tuple(
    tuple(
      (
        best_labels[original] >> (auxiliary_count - 1 - coordinate)
      ) & 1
      if original in best_labels else 0
      for original in range(1 << input_count)
    )
    for coordinate in range(auxiliary_count)
  )
  return AlternatingRelationQubo(
    "unknown",
    input_count,
    auxiliary_count,
    None,
    columns,
    len(history),
    len(lower_constraints),
    best_violation,
    perf_counter() - started,
    tuple(history),
    termination_message,
  )
