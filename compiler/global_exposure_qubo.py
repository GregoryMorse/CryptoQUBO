"""Continuous row-generation oracle for fixed auxiliary Boolean functions.

This is the global fallback for automatically proposed state refinements.  It
contains no integer variables: witness rows are fixed to zero, invalid lifted
rows receive unit margin, and negative true-fiber rows receive nonnegativity
cuts.  Gurobi proposes a continuous quadratic; the accepted result is instead
rationally reconstructed, scaled to integers, and exhaustively checked.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import gcd, lcm
from time import perf_counter
from typing import Callable, Mapping, Sequence

from .atom_qubo import _predicate_table, qubo_coefficient_count, qubo_features

__all__ = [
  "FixedWitnessQubo",
  "synthesize_fixed_witness_qubo",
  "verify_fixed_witness_qubo",
]


@dataclass(frozen=True)
class FixedWitnessQubo:
  status: str
  input_count: int
  auxiliary_count: int
  coefficients: tuple[int, ...] | None
  auxiliary_truth_columns: tuple[tuple[int, ...], ...]
  iterations: int
  cuts: int
  elapsed: float
  message: str


def _integer_coefficients(values, max_denominator: int) -> tuple[int, ...]:
  rationals = [
    Fraction(value.X).limit_denominator(max_denominator) for value in values
  ]
  denominator = 1
  for value in rationals:
    denominator = lcm(denominator, value.denominator)
  integers = [
    value.numerator * (denominator // value.denominator)
    for value in rationals
  ]
  divisor = 0
  for value in integers:
    divisor = gcd(divisor, abs(value))
  if not divisor:
    raise ValueError("the zero polynomial is not an exposure")
  return tuple(value // divisor for value in integers)


def _energy_vector(coefficients, bits):
  import numpy as np

  # Rational reconstruction can temporarily produce integers larger than a
  # machine word.  Keep the fast vectorized path whenever the full energy sum
  # is int64-safe, and fall back to Python big integers otherwise.
  magnitude = sum(abs(int(value)) for value in coefficients)
  dtype = np.int64 if magnitude <= np.iinfo(np.int64).max else object
  wide_bits = np.asarray(bits, dtype=dtype)
  result = np.full(wide_bits.shape[0], coefficients[0], dtype=dtype)
  width = bits.shape[1]
  result += wide_bits @ np.asarray(
    coefficients[1:1 + width], dtype=dtype
  )
  position = 1 + width
  for first in range(width):
    active = wide_bits[:, first]
    for second in range(first + 1, width):
      coefficient = coefficients[position]
      if coefficient:
        result += coefficient * active * wide_bits[:, second]
      position += 1
  return result


def _lifted_bits(variable_count: int):
  import numpy as np

  indices = np.arange(1 << variable_count, dtype=np.uint32)
  return ((indices[:, None] >> np.arange(
    variable_count - 1, -1, -1, dtype=np.uint32
  )) & 1).astype(np.int8)


def verify_fixed_witness_qubo(
  predicate: Callable[..., bool] | Sequence[bool],
  result: FixedWitnessQubo,
  *,
  care_mask: Sequence[int | bool] | None = None,
) -> tuple[bool, str]:
  if result.status != "sat" or result.coefficients is None:
    return False, "the result contains no QUBO"
  table = _predicate_table(predicate, result.input_count)
  care = (
    tuple(True for _ in table)
    if care_mask is None else tuple(map(bool, care_mask))
  )
  if len(care) != len(table):
    return False, "care mask dimension is incorrect"
  variable_count = result.input_count + result.auxiliary_count
  if len(result.coefficients) != qubo_coefficient_count(variable_count):
    return False, "coefficient dimension is incorrect"
  bits = _lifted_bits(variable_count)
  energies = _energy_vector(result.coefficients, bits)
  if int(energies.min()) < 0:
    return False, "the QUBO is negative"
  fiber_size = 1 << result.auxiliary_count
  minima = energies.reshape(1 << result.input_count, fiber_size).min(axis=1)
  if any(
      is_cared and ((minimum == 0) != expected)
      for minimum, expected, is_cared in zip(minima, table, care)
  ):
    return False, "the projected zero set is incorrect"
  for original_index, expected in enumerate(table):
    if not expected or not care[original_index]:
      continue
    auxiliary = 0
    for column in result.auxiliary_truth_columns:
      auxiliary = (auxiliary << 1) | int(column[original_index])
    if energies[(original_index << result.auxiliary_count) | auxiliary] != 0:
      return False, "a supplied witness does not have zero energy"
  return True, "exact exhaustive global verification passed"


def synthesize_fixed_witness_qubo(
  predicate: Callable[..., bool] | Sequence[bool],
  input_count: int,
  auxiliary_truth_columns: Sequence[Sequence[int | bool]],
  *,
  time_limit: float | None = None,
  maximum_iterations: int = 1000,
  cut_batch_size: int = 512,
  max_denominator: int = 1_000_000,
  minimize_l1: bool = True,
  eager_constraints: bool = False,
  care_mask: Sequence[int | bool] | None = None,
  threads: int = 1,
  fixed_coefficients: Mapping[int, int | float] | None = None,
  l1_coefficient_indices: Sequence[int] | None = None,
) -> FixedWitnessQubo:
  """Find a global ideal QUBO for fixed witnesses by continuous LP.

  The default CEGAR formulation avoids materializing every lifted inequality.
  ``eager_constraints`` instead installs the complete finite cube with one
  matrix constraint.  It is useful for small relations whose separation loop
  otherwise discovers a long sequence of nearly active rows.
  """

  if maximum_iterations < 1 or cut_batch_size < 1:
    raise ValueError("iteration and cut batch bounds must be positive")
  if threads < 1:
    raise ValueError("threads must be positive")
  try:
    import gurobipy as gp
    from gurobipy import GRB
    import numpy as np
  except ImportError as error:  # pragma: no cover
    raise RuntimeError("gurobipy and numpy are required") from error
  table = _predicate_table(predicate, input_count)
  care = (
    tuple(True for _ in table)
    if care_mask is None else tuple(map(bool, care_mask))
  )
  if len(care) != len(table):
    raise ValueError("care mask must have 2**input_count rows")
  columns = tuple(tuple(int(value) for value in column)
                  for column in auxiliary_truth_columns)
  if any(len(column) != 1 << input_count for column in columns):
    raise ValueError("every auxiliary column must have 2**input_count rows")
  if any(value not in (0, 1) for column in columns for value in column):
    raise ValueError("auxiliary columns must be Boolean")
  auxiliary_count = len(columns)
  variable_count = input_count + auxiliary_count
  coefficient_count = qubo_coefficient_count(variable_count)
  fixed = {
    int(index): float(value)
    for index, value in (fixed_coefficients or {}).items()
  }
  if any(not 0 <= index < coefficient_count for index in fixed):
    raise ValueError("fixed coefficient index is out of range")
  objective_indices = (
    tuple(range(coefficient_count))
    if l1_coefficient_indices is None else
    tuple(dict.fromkeys(map(int, l1_coefficient_indices)))
  )
  if any(not 0 <= index < coefficient_count for index in objective_indices):
    raise ValueError("L1 objective coefficient index is out of range")
  started = perf_counter()
  bits = _lifted_bits(variable_count)
  false_lifted = np.repeat(
    np.asarray(care, dtype=bool) & np.logical_not(np.asarray(table)),
    1 << auxiliary_count,
  )

  model = gp.Model("fixed-witness-global-exposure")
  model.Params.OutputFlag = 0
  model.Params.Threads = int(threads)
  if time_limit is not None:
    model.Params.TimeLimit = max(0.01, time_limit)
  coefficients = [model.addVar(lb=-GRB.INFINITY, name=f"q_{index}")
                  for index in range(coefficient_count)]
  absolute = [model.addVar(lb=0, name=f"aq_{index}")
              for index in range(coefficient_count)]
  for value, bound in zip(coefficients, absolute):
    model.addConstr(bound >= value)
    model.addConstr(bound >= -value)
  for index, value in fixed.items():
    model.addConstr(coefficients[index] == value)

  def expression(row_index: int):
    features = qubo_features(tuple(int(value) for value in bits[row_index]))
    return gp.quicksum(
      feature * coefficient
      for feature, coefficient in zip(features, coefficients) if feature
    )

  witness_indices = []
  for original_index, expected in enumerate(table):
    if not expected or not care[original_index]:
      continue
    auxiliary = 0
    for column in columns:
      auxiliary = (auxiliary << 1) | column[original_index]
    row_index = (original_index << auxiliary_count) | auxiliary
    witness_indices.append(row_index)
    model.addConstr(expression(row_index) == 0)
  if eager_constraints:
    feature_columns = [
      np.ones(bits.shape[0], dtype=np.int8),
      *(bits[:, index] for index in range(variable_count)),
    ]
    feature_columns.extend(
      bits[:, first] * bits[:, second]
      for first in range(variable_count)
      for second in range(first + 1, variable_count)
    )
    feature_matrix = np.column_stack(feature_columns)
    model.addMConstr(
      feature_matrix,
      gp.MVar.fromlist(coefficients),
      GRB.GREATER_EQUAL,
      false_lifted.astype(np.float64),
    )
    # Gurobi has copied the matrix.  Do not retain another dense cube or a
    # Python set containing every row while the LP and exact verifier run.
    del feature_matrix, feature_columns
    cut_rows: set[int] | range = range(bits.shape[0])
  else:
    false_rows = np.flatnonzero(false_lifted)
    if false_rows.size:
      first_false = int(false_rows[0])
      model.addConstr(expression(first_false) >= 1)
      cut_rows = {first_false}
    else:
      model.addConstr(expression(0) >= 0)
      cut_rows = {0}
  model.setObjective(
    gp.quicksum(absolute[index] for index in objective_indices)
    if minimize_l1 else 0.0,
    GRB.MINIMIZE,
  )

  for iteration in range(1, maximum_iterations + 1):
    if time_limit is not None:
      remaining = time_limit - (perf_counter() - started)
      if remaining <= 0:
        break
      model.Params.TimeLimit = max(0.01, remaining)
    model.optimize()
    if model.Status == GRB.INFEASIBLE:
      return FixedWitnessQubo(
        "infeasible", input_count, auxiliary_count, None, columns,
        iteration, len(cut_rows), perf_counter() - started,
        "fixed witness rows admit no global quadratic exposure",
      )
    if model.Status not in (GRB.OPTIMAL, GRB.SUBOPTIMAL):
      break
    floating = [value.X for value in coefficients]
    energies = np.zeros(bits.shape[0], dtype=np.float64)
    energies += floating[0]
    energies += bits @ np.asarray(
      floating[1:1 + variable_count], dtype=np.float64
    )
    position = 1 + variable_count
    for first in range(variable_count):
      active = bits[:, first]
      for second in range(first + 1, variable_count):
        value = floating[position]
        if abs(value) > 1e-14:
          energies += value * active * bits[:, second]
        position += 1
    deficits = np.maximum(-energies, 0.0)
    deficits[false_lifted] = np.maximum(
      1.0 - energies[false_lifted], 0.0
    )
    deficits[np.asarray(witness_indices, dtype=np.int64)] = 0
    violating = np.flatnonzero(deficits > 1e-7)
    if violating.size:
      # Rank only rows that are not constraints already.  Ranking the complete
      # violating set first can fill the whole batch with old active cuts and
      # add just one (or no) new row per iteration.  That turns row generation
      # into an accidental one-cut loop on otherwise small finite problems.
      unseen = np.asarray(
        [int(row) for row in violating if int(row) not in cut_rows],
        dtype=np.int64,
      )
      if not unseen.size:
        break
      order = unseen[np.argsort(deficits[unseen])[-cut_batch_size:]]
      for row in order:
        row = int(row)
        model.addConstr(expression(row) >= (1 if false_lifted[row] else 0))
        cut_rows.add(row)
      continue

    integers = _integer_coefficients(coefficients, max_denominator)
    provisional = FixedWitnessQubo(
      "sat", input_count, auxiliary_count, integers, columns,
      iteration, len(cut_rows), perf_counter() - started, "provisional",
    )
    valid, message = verify_fixed_witness_qubo(
      predicate, provisional, care_mask=care
    )
    if valid:
      return FixedWitnessQubo(
        "sat", input_count, auxiliary_count, integers, columns,
        iteration, len(cut_rows), perf_counter() - started, message,
      )
    exact_energies = _energy_vector(integers, bits)
    exact_bad = np.flatnonzero(
      (exact_energies < 0) | (false_lifted & (exact_energies < 1))
    )
    new_rows = [int(row) for row in exact_bad[:cut_batch_size]
                if int(row) not in cut_rows]
    if not new_rows:
      break
    for row in new_rows:
      model.addConstr(expression(row) >= (1 if false_lifted[row] else 0))
      cut_rows.add(row)
  return FixedWitnessQubo(
    "unknown", input_count, auxiliary_count, None, columns,
    maximum_iterations, len(cut_rows), perf_counter() - started,
    "global exposure row generation reached its bound",
  )
