#!/usr/bin/env python3
"""Search compact QUBOs for normalized binary-to-unit-log conversion.

After fixing the sign class, an odd value modulo ``2**r`` is either ``y`` or
``-y`` with ``y == 1 (mod 4)``.  Write

  y = 1 + 4*z = 5**e (mod 2**r).

This script searches an existential QUBO relating the ``r-2`` bits of ``z``
to the ``r-2`` bits of ``e``.  Auxiliary labels are selected jointly by a
bounded HiGHS MILP; coefficients remain continuous because any feasible
rational polyhedron contains a rational point.  A result is admitted only
after rational reconstruction and exact exhaustive verification.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.unit_log_factoring import mahler_lift_trace


def _features(bits: tuple[int, ...]) -> tuple[int, ...]:
  return (
    *bits,
    *(bits[first] * bits[second]
      for first in range(len(bits))
      for second in range(first + 1, len(bits))),
    1,
  )


def _quadratic_feature_names(bit_names: tuple[str, ...]) -> tuple[str, ...]:
  return (
    *bit_names,
    *(
      f"{bit_names[first]}*{bit_names[second]}"
      for first in range(len(bit_names))
      for second in range(first + 1, len(bit_names))
    ),
    "1",
  )


def _gf2_column_basis(
    rows: tuple[tuple[int, ...], ...],
) -> tuple[tuple[int, ...], tuple[int, ...]]:
  """Return independent columns and every column's coordinates over them."""
  if not rows:
    return (), ()
  column_count = len(rows[0])
  if any(len(row) != column_count for row in rows):
    raise ValueError("inconsistent GF(2) feature row widths")
  pivots: dict[int, tuple[int, int]] = {}
  selected: list[int] = []
  coordinates: list[int] = []
  for column in range(column_count):
    vector = sum(
      (int(row[column]) & 1) << row_index
      for row_index, row in enumerate(rows)
    )
    coordinate = 0
    while vector:
      pivot = vector.bit_length() - 1
      prior = pivots.get(pivot)
      if prior is None:
        basis_index = len(selected)
        selected.append(column)
        pivots[pivot] = (
          vector,
          coordinate ^ (1 << basis_index),
        )
        coordinates.append(1 << basis_index)
        break
      vector ^= prior[0]
      coordinate ^= prior[1]
    else:
      coordinates.append(coordinate)
  return tuple(selected), tuple(coordinates)


def _graph(
    exponent: int,
    generator: int = 5,
) -> tuple[tuple[int, ...], ...]:
  width = exponent - 2
  modulus = 1 << exponent
  residue_to_log: dict[int, int] = {}
  residue = 1
  for logarithm in range(1 << width):
    if residue in residue_to_log:
      raise ValueError(
        f"generator {generator} does not have order 2**{width} "
        f"modulo 2**{exponent}"
      )
    residue_to_log[residue] = logarithm
    residue = residue * generator % modulus
  if residue != 1:
    raise ValueError("generator power cycle did not close")
  principal_units = {1 + 4 * value for value in range(1 << width)}
  if set(residue_to_log) != principal_units:
    raise ValueError(
      f"generator {generator} does not generate the 1 mod 4 units "
      f"modulo 2**{exponent}"
    )
  return tuple(
    tuple((value >> bit) & 1 for bit in range(width))
    + tuple(
      (residue_to_log[1 + 4 * value] >> bit) & 1
      for bit in range(width)
    )
    for value in range(1 << width)
  )


def _integerize(values) -> tuple[int, ...]:
  rational = tuple(
    Fraction(float(value)).limit_denominator(1_000_000)
    for value in values
  )
  denominator = math.lcm(*(value.denominator for value in rational))
  integers = tuple(
    value.numerator * (denominator // value.denominator)
    for value in rational
  )
  divisor = math.gcd(*(abs(value) for value in integers))
  return (
    tuple(value // divisor for value in integers)
    if divisor > 1 else integers
  )


def _verify(
    exponent: int,
    auxiliary_bits: int,
    coefficients: tuple[int, ...],
    generator: int = 5,
) -> tuple[bool, tuple[tuple[int, ...], ...], str]:
  graph = set(_graph(exponent, generator))
  original_bits = 2 * (exponent - 2)
  auxiliaries = tuple(
    itertools.product((0, 1), repeat=auxiliary_bits)
  )
  witnesses = []
  for original in itertools.product((0, 1), repeat=original_bits):
    valid = original in graph
    energies = tuple(
      sum(
        coefficient * feature
        for coefficient, feature in zip(
          coefficients, _features(original + auxiliary)
        )
      )
      for auxiliary in auxiliaries
    )
    if min(energies) < 0:
      return False, (), f"negative energy at {original}: {min(energies)}"
    if valid:
      zero = next(
        (auxiliary for auxiliary, energy in zip(auxiliaries, energies)
         if energy == 0),
        None,
      )
      if zero is None:
        return False, (), f"valid row has no zero witness: {original}"
      witnesses.append(original + zero)
    elif min(energies) <= 0:
      return False, (), f"invalid row has nonpositive energy: {original}"
  return True, tuple(witnesses), "verified"


def _exact_integer_coefficients(
    features: tuple[tuple[int, ...], ...],
    lifted: tuple[tuple[tuple[int, ...], tuple[int, ...]], ...],
    graph_set: set[tuple[int, ...]],
    zero_rows: tuple[int, ...],
    *,
    coefficient_bound: int,
    timeout: float,
) -> tuple[int, ...] | None:
  """Exactify a fixed auxiliary codebook with a pure integer coefficient MIP."""
  feature_count = len(features[0])
  row_indices: list[int] = []
  column_indices: list[int] = []
  values: list[int] = []
  lower: list[float] = []
  upper: list[float] = []

  def add(feature, minimum, maximum) -> None:
    row = len(lower)
    for column, value in enumerate(feature):
      if value:
        row_indices.append(row)
        column_indices.append(column)
        values.append(value)
    lower.append(minimum)
    upper.append(maximum)

  for feature, (original, _auxiliary) in zip(features, lifted):
    add(feature, 0 if original in graph_set else 1, np.inf)
  for row in zero_rows:
    add(features[row], 0, 0)
  matrix = coo_array(
    (values, (row_indices, column_indices)),
    shape=(len(lower), feature_count),
  ).tocsc()
  result = milp(
    np.zeros(feature_count),
    integrality=np.ones(feature_count),
    bounds=Bounds(
      np.full(feature_count, -coefficient_bound),
      np.full(feature_count, coefficient_bound),
    ),
    constraints=LinearConstraint(matrix, lower, upper),
    options={"presolve": True, "time_limit": timeout},
  )
  if result.x is None:
    return None
  return tuple(int(round(value)) for value in result.x)


def search(
    exponent: int,
    auxiliary_bits: int,
    *,
    coefficient_bound: float,
    timeout: float,
    fixed_prefix_labels: dict[int, tuple[int, ...]] | None = None,
    fixed_full_labels: dict[int, tuple[int, ...]] | None = None,
    initial_full_labels: dict[int, tuple[int, ...]] | None = None,
    backend: str = "scipy",
    threads: int = 1,
    soft_memory_limit_gb: float = 16,
    no_rel_heuristic_seconds: float = 0,
    lazy_separation_batch: int = 0,
    outer_separation_batch: int = 0,
    solution_checkpoint: Path | None = None,
    generator: int = 5,
    quadratic_suffix_weight: int = 0,
    quadratic_suffix_starts: tuple[tuple[str, ...], ...] = (),
    fixed_quadratic_suffix_starts: int = 0,
    quadratic_feature_basis: bool = False,
    transition_labels: dict[int, tuple[int, ...]] | None = None,
    transition_width: int = 0,
) -> dict[str, object]:
  started = time.perf_counter()
  graph = _graph(exponent, generator)
  graph_set = set(graph)
  width = exponent - 2
  original_bits = 2 * (exponent - 2)
  originals = tuple(itertools.product((0, 1), repeat=original_bits))
  auxiliaries = tuple(
    itertools.product((0, 1), repeat=auxiliary_bits)
  )
  lifted = tuple(
    (original, auxiliary)
    for original in originals for auxiliary in auxiliaries
  )
  features = tuple(
    _features(original + auxiliary)
    for original, auxiliary in lifted
  )
  feature_count = len(features[0])
  fixed_prefix_width = (
    len(next(iter(fixed_prefix_labels.values())))
    if fixed_prefix_labels else 0
  )
  fixed_prefix_input_bits = (
    (len(fixed_prefix_labels)-1).bit_length()
    if fixed_prefix_labels else 0
  )
  if fixed_prefix_labels and fixed_full_labels:
    raise ValueError("prefix and full-label constraints are exclusive")
  if transition_labels and (fixed_prefix_labels or fixed_full_labels):
    raise ValueError(
      "transition synthesis is exclusive with fixed label constraints"
    )
  transition_auxiliaries = (
    len(next(iter(transition_labels.values())))
    if transition_labels else 0
  )
  if transition_labels:
    if not 0 < transition_width < width:
      raise ValueError("transition width must be smaller than target width")
    if set(transition_labels) != set(range(1 << transition_width)):
      raise ValueError(
        "transition labels do not cover their complete input width"
      )
    if any(
        len(label) != transition_auxiliaries
        for label in transition_labels.values()
    ):
      raise ValueError("transition labels have inconsistent widths")
  free_suffix_width = auxiliary_bits - fixed_prefix_width
  if quadratic_suffix_weight:
    if backend != "gurobi":
      raise ValueError(
        "sparse quadratic auxiliary formulas require backend=gurobi"
      )
    if not fixed_prefix_labels and not transition_labels:
      raise ValueError(
        "sparse quadratic auxiliary formulas require fixed prefix or "
        "transition labels"
      )
    if free_suffix_width <= 0:
      raise ValueError(
        "sparse quadratic auxiliary formulas require a free suffix"
      )
    if len(quadratic_suffix_starts) > free_suffix_width:
      raise ValueError(
        "more quadratic suffix starts than free suffix auxiliaries"
      )
  if transition_labels and not quadratic_suffix_weight:
    raise ValueError(
      "transition synthesis requires sparse quadratic state formulas"
    )
  if not 0 <= fixed_quadratic_suffix_starts <= len(
      quadratic_suffix_starts
  ):
    raise ValueError(
      "fixed quadratic suffix count exceeds supplied starts"
    )
  valid_rows = tuple(
    row for row, (original, _auxiliary) in enumerate(lifted)
    if (
      original in graph_set
      and (
        not fixed_prefix_labels
        or _auxiliary[:fixed_prefix_width] == fixed_prefix_labels[
          sum(
            original[bit] << bit
            for bit in range(fixed_prefix_input_bits)
          )
        ]
      )
      and (
        not fixed_full_labels
        or (
          (z_value := sum(
            original[bit] << bit for bit in range(width)
          )) not in fixed_full_labels
          or _auxiliary == fixed_full_labels[z_value]
        )
      )
    )
  )
  selectors = {
    row: feature_count + offset
    for offset, row in enumerate(valid_rows)
  }
  variable_count = feature_count + len(selectors)
  big_m = coefficient_bound * feature_count
  row_indices: list[int] = []
  column_indices: list[int] = []
  values: list[float] = []
  lower: list[float] = []
  upper: list[float] = []

  def add(entries, minimum, maximum) -> None:
    row = len(lower)
    for column, value in entries:
      if value:
        row_indices.append(row)
        column_indices.append(column)
        values.append(float(value))
    lower.append(float(minimum))
    upper.append(float(maximum))

  for row, (original, _auxiliary) in enumerate(lifted):
    energy = tuple(
      (column, value)
      for column, value in enumerate(features[row]) if value
    )
    valid = original in graph_set
    if lazy_separation_batch <= 0 and outer_separation_batch <= 0:
      add(energy, 0 if valid else 1, np.inf)
    if row in selectors and backend != "gurobi":
      add(
        (*energy, (selectors[row], big_m)),
        -np.inf,
        big_m,
      )
  rows_by_original = {original: [] for original in graph}
  for row in valid_rows:
    rows_by_original[lifted[row][0]].append(row)
  for original in graph:
    add(
      ((selectors[row], 1) for row in rows_by_original[original]),
      1,
      1,
    )

  # Every auxiliary bit may be complemented independently without changing
  # whether an existential QUBO exists.  Choose the all-zero auxiliary word
  # for the graph's all-zero row to remove all of those equivalent branches.
  # This is a lossless symmetry break: complementing each auxiliary on which
  # an arbitrary witness is one maps that witness to zero and preserves
  # quadratic degree.
  zero_original = (0,) * original_bits
  zero_lifted_row = lifted.index(
    (zero_original, (0,) * auxiliary_bits)
  )
  add(((selectors[zero_lifted_row], 1),), 1, 1)

  matrix = coo_array(
    (values, (row_indices, column_indices)),
    shape=(len(lower), variable_count),
  ).tocsc()
  if backend == "gurobi":
    try:
      import gurobipy as gp
    except ImportError as error:
      raise RuntimeError("gurobipy is required for backend=gurobi") from error
    model = gp.Model("power_two_unit_log_interface")
    model.Params.OutputFlag = 1
    model.Params.TimeLimit = timeout
    model.Params.Threads = threads
    model.Params.MIPFocus = 1
    model.Params.Heuristics = 0.5
    # Starts specify the structural labels/masks but usually leave the
    # continuous QUBO coefficients for the LP.  Do not spend a hidden
    # 500-node sub-MIP repairing a start after a separation batch rejects it.
    model.Params.StartNodeLimit = 0
    model.Params.SoftMemLimit = soft_memory_limit_gb
    if no_rel_heuristic_seconds > 0:
      model.Params.NoRelHeurTime = no_rel_heuristic_seconds
      model.Params.PumpPasses = 20
    if lazy_separation_batch > 0:
      model.Params.LazyConstraints = 1
      model.Params.PreCrush = 1
    variables = model.addMVar(
      variable_count,
      lb=np.concatenate((
        np.full(feature_count, -coefficient_bound),
        np.zeros(len(selectors)),
      )),
      ub=np.concatenate((
        np.full(feature_count, coefficient_bound),
        np.ones(len(selectors)),
      )),
      vtype=gp.GRB.CONTINUOUS,
      name="x",
    )
    quadratic_masks = None
    quadratic_label_variables = None
    quadratic_original_features = None
    quadratic_feature_names = None
    quadratic_feature_raw_count = 0
    quadratic_feature_basis_rank = 0
    for column in range(feature_count, variable_count):
      variables[column].VType = gp.GRB.BINARY
    # A complete, structurally meaningful MIP start: use the newest normalized
    # input bit as the one newly introduced auxiliary color.  Gurobi may
    # repair this start; the prefix auxiliary colors are already fixed.
    if (
        fixed_prefix_labels
        and auxiliary_bits > fixed_prefix_width
        and lazy_separation_batch <= 0
        and not quadratic_suffix_weight
    ):
      newest_input_bit = fixed_prefix_input_bits
      for original in graph:
        guess = original[newest_input_bit]
        for row in rows_by_original[original]:
          variables[selectors[row]].Start = int(
            lifted[row][1][-1] == guess
          )
    if initial_full_labels:
      for original in graph:
        z_value = sum(
          original[bit] << bit for bit in range(width)
        )
        label = initial_full_labels.get(z_value)
        if label is None:
          continue
        for row in rows_by_original[original]:
          variables[selectors[row]].Start = int(
            lifted[row][1] == label
          )
    lower_array = np.asarray(lower)
    upper_array = np.asarray(upper)
    finite_lower = np.isfinite(lower_array)
    finite_upper = np.isfinite(upper_array)
    if finite_lower.any():
      model.addMConstr(
        matrix[finite_lower], variables, ">=", lower_array[finite_lower]
      )
    if finite_upper.any():
      model.addMConstr(
        matrix[finite_upper], variables, "<=", upper_array[finite_upper]
      )
    coefficient_variables = variables[:feature_count]
    for row, selector in selectors.items():
      model.addGenConstrIndicator(
        variables[selector],
        True,
        np.asarray(features[row], dtype=float) @ coefficient_variables,
        gp.GRB.EQUAL,
        0,
      )
    if quadratic_suffix_weight:
      bit_names = tuple(
        f"z{bit}" for bit in range(width)
      ) + tuple(
        f"e{bit}" for bit in range(width)
      )
      transition_atom_names = (
        tuple(f"old_a{bit}" for bit in range(transition_auxiliaries))
        + ("lucas", "old_carry", "carry")
        if transition_labels else ()
      )
      raw_quadratic_feature_names = _quadratic_feature_names(
        bit_names + transition_atom_names
      )
      raw_quadratic_feature_index = {
        name: index
        for index, name in enumerate(raw_quadratic_feature_names)
      }
      raw_quadratic_original_features = {}
      for original in graph:
        atoms = original
        if transition_labels:
          low = sum(
            original[bit] << bit for bit in range(transition_width)
          )
          exponent_value = sum(
            original[width + bit] << bit for bit in range(width)
          )
          order = (exponent - 1) // 2
          lucas = (
            int((exponent_value & order) == order)
            if exponent & 1 else 0
          )
          carry = original[width - 1] ^ original[2 * width - 1]
          old_carry = carry ^ lucas
          atoms = (
            *original,
            *transition_labels[low],
            lucas,
            old_carry,
            carry,
          )
        raw_quadratic_original_features[original] = _features(atoms)
      quadratic_feature_raw_count = len(raw_quadratic_feature_names)
      if quadratic_feature_basis:
        selected_features, raw_feature_coordinates = _gf2_column_basis(
          tuple(
            raw_quadratic_original_features[original]
            for original in graph
          )
        )
      else:
        selected_features = tuple(range(quadratic_feature_raw_count))
        raw_feature_coordinates = tuple(
          1 << feature for feature in selected_features
        )
      quadratic_feature_names = tuple(
        raw_quadratic_feature_names[feature]
        for feature in selected_features
      )
      quadratic_feature_basis_rank = len(quadratic_feature_names)
      quadratic_original_features = {
        original: tuple(
          raw_quadratic_original_features[original][feature]
          for feature in selected_features
        )
        for original in graph
      }
      start_feature_indices = []
      for suffix in range(free_suffix_width):
        if suffix < len(quadratic_suffix_starts):
          requested = quadratic_suffix_starts[suffix]
          unknown = set(requested).difference(
            raw_quadratic_feature_index
          )
          if unknown:
            raise ValueError(
              "unknown quadratic suffix features: "
              + ", ".join(sorted(unknown))
            )
        else:
          guess_bit = min(
            (
              transition_width
              if transition_labels else fixed_prefix_input_bits
            ) + suffix,
            width - 1,
          )
          requested = (f"z{guess_bit}",)
        coordinate = 0
        for name in requested:
          coordinate ^= raw_feature_coordinates[
            raw_quadratic_feature_index[name]
          ]
        chosen = tuple(
          feature
          for feature in range(len(quadratic_feature_names))
          if coordinate & (1 << feature)
        )
        if len(chosen) > quadratic_suffix_weight:
          raise ValueError(
            "quadratic suffix start exceeds the configured weight"
          )
        start_feature_indices.append(chosen)
      quadratic_masks = model.addMVar(
        (free_suffix_width, len(quadratic_feature_names)),
        vtype=gp.GRB.BINARY,
        name="quadratic_mask",
      )
      quadratic_label_variables = model.addMVar(
        (len(graph), free_suffix_width),
        vtype=gp.GRB.BINARY,
        name="quadratic_label",
      )
      quadratic_parity_variables = model.addMVar(
        (len(graph), free_suffix_width),
        lb=0,
        ub=len(quadratic_feature_names) // 2,
        vtype=gp.GRB.INTEGER,
        name="quadratic_parity",
      )
      for suffix in range(free_suffix_width):
        model.addConstr(
          quadratic_masks[suffix, :].sum()
          <= quadratic_suffix_weight
        )
        chosen = set(start_feature_indices[suffix])
        for feature in range(len(quadratic_feature_names)):
          quadratic_masks[suffix, feature].Start = int(
            feature in chosen
          )
          if suffix < fixed_quadratic_suffix_starts:
            model.addConstr(
              quadratic_masks[suffix, feature]
              == int(feature in chosen)
            )
      for graph_row, original in enumerate(graph):
        active_features = tuple(
          index for index, value in enumerate(
            quadratic_original_features[original]
          ) if value
        )
        for suffix in range(free_suffix_width):
          auxiliary_bit = fixed_prefix_width + suffix
          model.addConstr(
            quadratic_label_variables[graph_row, suffix]
            == gp.quicksum(
              variables[selectors[row]]
              for row in rows_by_original[original]
              if lifted[row][1][auxiliary_bit]
            )
          )
          model.addConstr(
            gp.quicksum(
              quadratic_masks[suffix, feature]
              for feature in active_features
            ) - quadratic_label_variables[graph_row, suffix]
            == 2 * quadratic_parity_variables[graph_row, suffix]
          )
          label_start = sum(
            feature in start_feature_indices[suffix]
            for feature in active_features
          ) % 2
          quadratic_label_variables[graph_row, suffix].Start = label_start
          quadratic_parity_variables[graph_row, suffix].Start = (
            sum(
              feature in start_feature_indices[suffix]
              for feature in active_features
            ) - label_start
          ) // 2
      for original in graph:
        active_features = tuple(
          index for index, value in enumerate(
            quadratic_original_features[original]
          ) if value
        )
        suffix_label = tuple(
          sum(
            feature in start_feature_indices[suffix]
            for feature in active_features
          ) % 2
          for suffix in range(free_suffix_width)
        )
        prefix_label = (
          fixed_prefix_labels[
            sum(
              original[bit] << bit
              for bit in range(fixed_prefix_input_bits)
            )
          ]
          if fixed_prefix_labels else ()
        )
        wanted_label = prefix_label + suffix_label
        for row in rows_by_original[original]:
          variables[selectors[row]].Start = int(
            lifted[row][1] == wanted_label
          )
    model.setObjective(0)
    if lazy_separation_batch > 0:
      feature_array = np.asarray(features, dtype=np.int8)
      required_energy = np.fromiter(
        (0 if original in graph_set else 1 for original, _ in lifted),
        dtype=float,
        count=len(lifted),
      )
      separated_rows: set[int] = set()

      def separate(model, where) -> None:
        if where != gp.GRB.Callback.MIPSOL:
          return
        candidate = np.asarray(
          model.cbGetSolution(coefficient_variables), dtype=float
        )
        violations = required_energy - feature_array @ candidate
        rows = np.flatnonzero(violations > 1e-6)
        if not len(rows):
          return
        rows = rows[np.argsort(violations[rows])[-lazy_separation_batch:]]
        for row in rows:
          row = int(row)
          active = np.flatnonzero(feature_array[row])
          # Add the cut again if Gurobi presents a candidate that still
          # violates it.  In particular, MIP-start processing can revisit a
          # candidate across callback phases before an earlier lazy cut has
          # been incorporated.  Suppressing the repeated cut here allowed
          # such a candidate to be accepted as a false floating solution.
          model.cbLazy(
            gp.quicksum(coefficient_variables[int(i)] for i in active)
            >= required_energy[row]
          )
          separated_rows.add(row)

      model.optimize(separate)
      outer_verified = True
    elif outer_separation_batch > 0:
      feature_array = np.asarray(features, dtype=np.int8)
      required_energy = np.fromiter(
        (0 if original in graph_set else 1 for original, _ in lifted),
        dtype=float,
        count=len(lifted),
      )
      separated_rows: set[int] = set()
      outer_rounds = 0
      outer_verified = False
      while time.perf_counter() - started < timeout:
        model.Params.TimeLimit = max(
          1.0, timeout - (time.perf_counter() - started)
        )
        model.optimize()
        if not model.SolCount:
          break
        candidate = np.asarray(coefficient_variables.X, dtype=float)
        violations = required_energy - feature_array @ candidate
        rows = np.flatnonzero(violations > 1e-6)
        if not len(rows):
          outer_verified = True
          break
        if len(rows) > outer_separation_batch:
          rows = rows[
            np.argpartition(
              violations[rows], -outer_separation_batch
            )[-outer_separation_batch:]
          ]
        # These are ordinary model constraints, not callback-local cuts.
        # Re-optimizing therefore gives a simple, independently auditable
        # constraint-generation loop.
        model.addMConstr(
          feature_array[rows],
          coefficient_variables,
          ">=",
          required_energy[rows],
        )
        separated_rows.update(int(row) for row in rows)
        outer_rounds += 1
    else:
      model.optimize()
      outer_verified = True
    solution = (
      np.asarray(variables.X) if model.SolCount else None
    )
    quadratic_mask_solution = (
      np.asarray(quadratic_masks.X)
      if solution is not None and quadratic_masks is not None
      else None
    )
    if outer_separation_batch > 0 and not outer_verified:
      solution = None
    if model.Status == gp.GRB.INFEASIBLE:
      result_status = 2
    elif solution is not None:
      result_status = 0
    elif model.Status in (gp.GRB.TIME_LIMIT, gp.GRB.MEM_LIMIT):
      result_status = 1
    else:
      result_status = 4
    solver_message = (
      f"Gurobi status={model.Status}, solutions={model.SolCount}, "
      f"nodes={model.NodeCount:g}"
      + (
        f", separation_rounds={outer_rounds}, "
        f"separated_rows={len(separated_rows)}"
        if outer_separation_batch > 0 else ""
      )
    )
  else:
    result = milp(
      np.zeros(variable_count),
      integrality=np.concatenate((
        np.zeros(feature_count),
        np.ones(len(selectors)),
      )),
      bounds=Bounds(
        np.concatenate((
          np.full(feature_count, -coefficient_bound),
          np.zeros(len(selectors)),
        )),
        np.concatenate((
          np.full(feature_count, coefficient_bound),
          np.ones(len(selectors)),
        )),
      ),
      constraints=LinearConstraint(matrix, lower, upper),
      options={"presolve": True, "time_limit": timeout},
    )
    solution = result.x
    result_status = result.status
    solver_message = result.message
    quadratic_mask_solution = None
    quadratic_feature_names = None
  payload: dict[str, object] = {
    "exponent": exponent,
    "generator": generator,
    "normalized_input_bits": exponent - 2,
    "unit_log_bits": exponent - 2,
    "original_variables": original_bits,
    "auxiliary_variables": auxiliary_bits,
    "total_variables": original_bits + auxiliary_bits,
    "status": {
      0: "sat",
      1: "timeout",
      2: "unsat",
      3: "unbounded",
      4: "solver_error",
    }.get(result_status, f"{backend}_{result_status}"),
    "seconds": time.perf_counter() - started,
    "solver": backend,
    "solver_message": solver_message,
    "coefficient_bound": coefficient_bound,
    "fixed_prefix_auxiliaries": fixed_prefix_width,
    "fixed_full_labels": len(fixed_full_labels or ()),
    "lazy_separation_batch": lazy_separation_batch,
    "outer_separation_batch": outer_separation_batch,
    "quadratic_suffix_weight": quadratic_suffix_weight,
    "quadratic_suffix_starts": [
      list(formula) for formula in quadratic_suffix_starts
    ],
    "fixed_quadratic_suffix_starts": fixed_quadratic_suffix_starts,
    "quadratic_feature_basis": quadratic_feature_basis,
    "quadratic_feature_raw_count": quadratic_feature_raw_count,
    "quadratic_feature_basis_rank": quadratic_feature_basis_rank,
    "transition_source_width": transition_width,
    "transition_source_auxiliaries": transition_auxiliaries,
  }
  if solution is None:
    return payload
  selected_rows = tuple(
    max(
      rows_by_original[original],
      key=lambda row: solution[selectors[row]],
    )
    for original in graph
  )
  if solution_checkpoint is not None:
    checkpoint = {
      "attempts": [{
        "exponent": exponent,
        "generator": generator,
        "auxiliary_variables": auxiliary_bits,
        "status": "floating_sat",
        "floating_coefficients": [
          float(value) for value in solution[:feature_count]
        ],
        "selected_auxiliary_codebook": [
          list(lifted[row][0] + lifted[row][1])
          for row in selected_rows
        ],
        **({
          "quadratic_suffix_formulas": [
            [
              quadratic_feature_names[index]
              for index, selected in enumerate(mask)
              if selected > 0.5
            ]
            for mask in quadratic_mask_solution
          ],
        } if quadratic_mask_solution is not None else {}),
      }]
    }
    solution_checkpoint.parent.mkdir(parents=True, exist_ok=True)
    solution_checkpoint.write_text(
      json.dumps(checkpoint, indent=2) + "\n", encoding="utf-8"
    )
  coefficients = _integerize(solution[:feature_count])
  verified, witnesses, message = _verify(
    exponent, auxiliary_bits, coefficients, generator
  )
  if not verified:
    remaining = max(1.0, timeout-(time.perf_counter()-started))
    exact = _exact_integer_coefficients(
      features,
      lifted,
      graph_set,
      selected_rows,
      coefficient_bound=1 << 20,
      timeout=remaining,
    )
    if exact is not None:
      exact_verified, exact_witnesses, exact_message = _verify(
        exponent, auxiliary_bits, exact, generator
      )
      if exact_verified:
        coefficients = exact
        verified = True
        witnesses = exact_witnesses
        message = exact_message
  payload.update({
    "status": "sat" if verified else "numerical_failure",
    "verification": message,
    "coefficients": list(coefficients),
    "maximum_absolute_coefficient": max(map(abs, coefficients)),
    "nonzero_coefficients": sum(value != 0 for value in coefficients),
    "zero_witnesses": [list(row) for row in witnesses],
    "selected_auxiliary_codebook": [
      list(lifted[row][0] + lifted[row][1])
      for row in selected_rows
    ],
    **({
      "quadratic_suffix_formulas": [
        [
          quadratic_feature_names[index]
          for index, selected in enumerate(mask)
          if selected > 0.5
        ]
        for mask in quadratic_mask_solution
      ],
    } if quadratic_mask_solution is not None else {}),
  })
  return payload


def _load_prefix_labels(
    path: Path,
    exponent: int,
    auxiliary_bits: int,
    generator: int = 5,
) -> dict[int, tuple[int, ...]]:
  payload = json.loads(path.read_text(encoding="utf-8"))
  attempt = next(
    (
      candidate for candidate in payload["attempts"]
      if candidate.get("status") == "sat"
    ),
    None,
  )
  if attempt is None:
    raise ValueError("prefix certificate has no SAT attempt")
  prefix_exponent = int(attempt["exponent"])
  prefix_generator = int(attempt.get("generator", 5))
  prefix_width = prefix_exponent-2
  prefix_auxiliaries = int(attempt["auxiliary_variables"])
  if not 3 <= prefix_exponent < exponent:
    raise ValueError("prefix exponent must be smaller than search exponent")
  if prefix_generator != generator:
    raise ValueError(
      "prefix certificate generator does not match the search generator"
    )
  if prefix_auxiliaries > auxiliary_bits:
    raise ValueError("prefix uses more auxiliaries than the current search")
  labels = {}
  for row in attempt["zero_witnesses"]:
    z = sum(int(row[bit]) << bit for bit in range(prefix_width))
    labels[z] = tuple(
      int(bit) for bit in row[-prefix_auxiliaries:]
    )
  if set(labels) != set(range(1 << prefix_width)):
    raise ValueError("prefix certificate does not cover every input")
  # Auxiliary complementation preserves quadratic encodability.  Normalize
  # the zero input's label so the general all-zero symmetry break remains
  # available.
  zero = labels[0]
  return {
    z: tuple(bit ^ base for bit, base in zip(label, zero))
    for z, label in labels.items()
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("exponent", type=int)
  parser.add_argument(
    "--generator",
    type=int,
    default=5,
    help="generator of the 1 mod 4 units; use -3 to test signed powers of 3",
  )
  parser.add_argument(
    "--fix-quadratic-suffix-start-count",
    type=int,
    default=0,
    help="fix this many leading --quadratic-suffix-start formulas",
  )
  parser.add_argument(
    "--quadratic-suffix-start",
    action="append",
    default=[],
    metavar="TERM[,TERM...]",
    help=(
      "MIP start for one suffix formula; repeat in auxiliary order, using "
      "names such as z5,e2,z3*e2"
    ),
  )
  parser.add_argument("--minimum-auxiliaries", type=int, default=0)
  parser.add_argument("--maximum-auxiliaries", type=int, default=4)
  parser.add_argument("--coefficient-bound", type=float, default=1024)
  parser.add_argument("--timeout", type=float, default=300)
  parser.add_argument(
    "--backend", choices=("scipy", "gurobi"), default="scipy"
  )
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=16)
  parser.add_argument("--no-rel-heuristic-seconds", type=float, default=0)
  parser.add_argument("--lazy-separation-batch", type=int, default=0)
  parser.add_argument("--outer-separation-batch", type=int, default=0)
  parser.add_argument(
    "--quadratic-suffix-weight",
    type=int,
    default=0,
    help=(
      "constrain each non-prefix auxiliary to a quadratic GF(2) formula "
      "with at most this many terms (Gurobi only)"
    ),
  )
  parser.add_argument(
    "--quadratic-feature-basis",
    action="store_true",
    help=(
      "replace the quadratic monomial dictionary by an exact independent "
      "GF(2) column basis on the valid graph"
    ),
  )
  parser.add_argument("--prefix-certificate", type=Path)
  parser.add_argument(
    "--transition-certificate",
    type=Path,
    help=(
      "learn every target auxiliary as a sparse transition from the "
      "preceding width's learned state and Mahler phase signals"
    ),
  )
  parser.add_argument(
    "--prefix-auxiliary-limit",
    type=int,
    help="keep only this many leading auxiliaries from the prefix certificate",
  )
  parser.add_argument("--floating-checkpoint", type=Path)
  parser.add_argument(
    "--fix-next-carry",
    action="store_true",
    help=(
      "fix the first auxiliary to the next triangular carry while allowing "
      "the remaining auxiliary labels to be discovered"
    ),
  )
  parser.add_argument(
    "--fix-mahler-carries",
    action="store_true",
    help=(
      "fix all auxiliaries to the old-term Mahler overflow bit at each "
      "lift; this tests the direct semantic recurrence as a codebook"
    ),
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.exponent < 3:
    parser.error("exponent must be at least three")
  try:
    _graph(args.exponent, args.generator)
  except ValueError as error:
    parser.error(str(error))
  if not 0 <= args.minimum_auxiliaries <= args.maximum_auxiliaries:
    parser.error("invalid auxiliary range")
  if args.threads < 1:
    parser.error("threads must be positive")
  if args.lazy_separation_batch < 0:
    parser.error("lazy separation batch must be nonnegative")
  if args.outer_separation_batch < 0:
    parser.error("outer separation batch must be nonnegative")
  if args.quadratic_suffix_weight < 0:
    parser.error("quadratic suffix weight must be nonnegative")
  if args.quadratic_feature_basis and not args.quadratic_suffix_weight:
    parser.error(
      "--quadratic-feature-basis requires --quadratic-suffix-weight"
    )
  if args.fix_quadratic_suffix_start_count < 0:
    parser.error("fixed quadratic suffix start count must be nonnegative")
  if args.lazy_separation_batch and args.outer_separation_batch:
    parser.error("lazy and outer separation are exclusive")
  if args.lazy_separation_batch and args.backend != "gurobi":
    parser.error("lazy separation requires backend=gurobi")
  prefix_labels = None
  transition_labels = None
  transition_width = 0
  fixed_modes = (
    int(args.fix_next_carry)
    + int(args.fix_mahler_carries)
    + int(args.prefix_certificate is not None)
    + int(args.transition_certificate is not None)
  )
  if fixed_modes > 1:
    parser.error(
      "--fix-next-carry, --fix-mahler-carries, and "
      "--prefix-certificate/--transition-certificate are exclusive"
    )
  if args.transition_certificate is not None:
    try:
      transition_labels = _load_prefix_labels(
        args.transition_certificate,
        args.exponent,
        args.maximum_auxiliaries,
        args.generator,
      )
      transition_width = (
        len(transition_labels) - 1
      ).bit_length()
      if transition_width != args.exponent - 3:
        raise ValueError(
          "transition certificate must be exactly one exponent smaller"
        )
      required = len(next(iter(transition_labels.values()))) + 1
      if (
          args.minimum_auxiliaries != args.maximum_auxiliaries
          or args.minimum_auxiliaries < required
      ):
        raise ValueError(
          "transition synthesis requires equal auxiliary bounds at least "
          f"source auxiliaries + 1 = {required}"
        )
    except (OSError, ValueError, KeyError) as error:
      parser.error(str(error))
  elif args.prefix_certificate is not None:
    try:
      prefix_labels = _load_prefix_labels(
        args.prefix_certificate,
        args.exponent,
        args.maximum_auxiliaries,
        args.generator,
      )
      if args.prefix_auxiliary_limit is not None:
        available = len(next(iter(prefix_labels.values())))
        if not 0 <= args.prefix_auxiliary_limit <= available:
          raise ValueError(
            "prefix auxiliary limit is outside the certificate width"
          )
        prefix_labels = {
          value: label[:args.prefix_auxiliary_limit]
          for value, label in prefix_labels.items()
        }
      prefix_auxiliaries = len(next(iter(prefix_labels.values())))
      if args.minimum_auxiliaries < prefix_auxiliaries:
        raise ValueError(
          "minimum auxiliaries is smaller than the fixed prefix"
        )
    except (OSError, ValueError, KeyError) as error:
      parser.error(str(error))
  elif args.fix_next_carry:
    width = args.exponent - 2
    extended_width = width + 1
    extended_graph = _graph(args.exponent + 1, args.generator)
    prefix_labels = {
      value: (
        extended_graph[value][width]
        ^ extended_graph[value][extended_width + width],
      )
      for value in range(1 << width)
    }
    zero = prefix_labels[0][0]
    prefix_labels = {
      value: (label[0] ^ zero,)
      for value, label in prefix_labels.items()
    }
  elif args.fix_mahler_carries:
    width = args.exponent - 2
    required = max(0, width - 2)
    if (
        args.minimum_auxiliaries != required
        or args.maximum_auxiliaries != required
    ):
      parser.error(
        "--fix-mahler-carries requires both auxiliary bounds to equal "
        f"r-4={required}"
      )
    graph = _graph(args.exponent, args.generator)
    prefix_labels = {}
    for value, row in enumerate(graph):
      exponent = sum(
        int(row[width + bit]) << bit for bit in range(width)
      )
      prefix_labels[value] = tuple(
        components[0]
        for components in mahler_lift_trace(exponent, width)[1:]
      )
  attempts = []
  for auxiliaries in range(
      args.minimum_auxiliaries, args.maximum_auxiliaries + 1
  ):
    result = search(
      args.exponent,
      auxiliaries,
      coefficient_bound=args.coefficient_bound,
      timeout=args.timeout,
      fixed_prefix_labels=prefix_labels,
      backend=args.backend,
      threads=args.threads,
      soft_memory_limit_gb=args.soft_memory_limit_gb,
      no_rel_heuristic_seconds=args.no_rel_heuristic_seconds,
      lazy_separation_batch=args.lazy_separation_batch,
      outer_separation_batch=args.outer_separation_batch,
      solution_checkpoint=args.floating_checkpoint,
      generator=args.generator,
      quadratic_suffix_weight=args.quadratic_suffix_weight,
      quadratic_suffix_starts=tuple(
        tuple(
          term.strip() for term in formula.split(",")
          if term.strip()
        )
        for formula in args.quadratic_suffix_start
      ),
      fixed_quadratic_suffix_starts=(
        args.fix_quadratic_suffix_start_count
      ),
      quadratic_feature_basis=args.quadratic_feature_basis,
      transition_labels=transition_labels,
      transition_width=transition_width,
    )
    attempts.append(result)
    print(json.dumps(result), flush=True)
    if result["status"] == "sat":
      break
  payload = {"attempts": attempts}
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
      json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
  main()
