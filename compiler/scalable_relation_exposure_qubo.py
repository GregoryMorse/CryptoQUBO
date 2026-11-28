"""Lazy global exposure for a fixed witness of any Boolean relation.

The ordinary fixed-witness oracle materializes the complete lifted cube and is
therefore limited to roughly twenty total variables.  This module keeps the
continuous coefficient problem but replaces the lifted cube by two exact
binary-quadratic separation problems:

* minimize the candidate QUBO over the whole Boolean cube;
* minimize it subject to the semantic row being false.

Only violating lifted rows become coefficient constraints.  Auxiliary truth
columns may be arbitrary dense Boolean functions; the oracle assigns them no
circuit interpretation.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import gcd, lcm
from time import perf_counter
from typing import Callable, Sequence

from .atom_qubo import _predicate_table, qubo_coefficient_count, qubo_features

__all__ = [
  "ScalableFixedRelationQubo",
  "synthesize_scalable_fixed_relation_qubo",
]


@dataclass(frozen=True)
class ScalableFixedRelationQubo:
  status: str
  input_count: int
  auxiliary_count: int
  coefficients: tuple[int, ...] | None
  auxiliary_truth_columns: tuple[tuple[int, ...], ...]
  iterations: int
  cuts: int
  separator_calls: int
  cut_row_indices: tuple[int, ...]
  elapsed: float
  message: str


def _bits(value: int, width: int) -> tuple[int, ...]:
  return tuple((value >> shift) & 1 for shift in reversed(range(width)))


def _energy(
    coefficients: Sequence[int | float],
    row: Sequence[int | bool],
) -> float:
  bits = tuple(map(int, row))
  result = float(coefficients[0])
  result += sum(
    float(value) * bit
    for value, bit in zip(coefficients[1:1 + len(bits)], bits)
  )
  position = 1 + len(bits)
  for first in range(len(bits)):
    for second in range(first + 1, len(bits)):
      result += (
        float(coefficients[position]) * bits[first] * bits[second]
      )
      position += 1
  return result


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


class _RelationSeparator:
  def __init__(
      self,
      table: Sequence[bool],
      input_count: int,
      auxiliary_count: int,
      *,
      require_false: bool,
      time_limit: float | None,
  ) -> None:
    import gurobipy as gp
    from gurobipy import GRB

    self._gp = gp
    self._grb = GRB
    self.input_count = input_count
    self.variable_count = input_count + auxiliary_count
    self.model = gp.Model(
      "false-relation-separator" if require_false
      else "global-relation-separator"
    )
    self.model.Params.OutputFlag = 0
    self.model.Params.Threads = 0
    self.model.Params.MIPGap = 0
    self.model.Params.NonConvex = 2
    self.model.Params.FeasibilityTol = 1e-9
    self.model.Params.IntFeasTol = 1e-9
    if time_limit is not None:
      self.model.Params.TimeLimit = max(0.01, time_limit)
    self.variables = tuple(
      self.model.addVar(vtype=GRB.BINARY, name=f"v_{index}")
      for index in range(self.variable_count)
    )
    if require_false:
      for row, valid in enumerate(table):
        if not valid:
          continue
        semantic = _bits(row, input_count)
        self.model.addConstr(
          gp.quicksum(
            (1 - self.variables[index]) if bit
            else self.variables[index]
            for index, bit in enumerate(semantic)
          ) >= 1
        )
    self.model.update()

  def separate(
      self,
      coefficients: Sequence[int | float],
  ) -> tuple[str, float | None, tuple[int, ...] | None]:
    gp, GRB = self._gp, self._grb
    expression = gp.QuadExpr(float(coefficients[0]))
    width = self.variable_count
    for variable, coefficient in zip(
        self.variables, coefficients[1:1 + width]
    ):
      if coefficient:
        expression += float(coefficient) * variable
    position = 1 + width
    for first in range(width):
      for second in range(first + 1, width):
        coefficient = coefficients[position]
        if coefficient:
          expression += (
            float(coefficient)
            * self.variables[first] * self.variables[second]
          )
        position += 1
    self.model.setObjective(expression, GRB.MINIMIZE)
    self.model.optimize()
    if self.model.Status == GRB.OPTIMAL:
      row = tuple(int(variable.X > 0.5) for variable in self.variables)
      return "optimal", _energy(coefficients, row), row
    if self.model.SolCount:
      row = tuple(int(variable.X > 0.5) for variable in self.variables)
      return "bounded", _energy(coefficients, row), row
    return "unknown", None, None

  def separate_many(
      self,
      coefficients: Sequence[int | float],
      maximum_solutions: int,
  ) -> tuple[str, tuple[tuple[float, tuple[int, ...]], ...]]:
    """Return a pool of the best distinct lifted rows."""

    if maximum_solutions < 1:
      raise ValueError("maximum_solutions must be positive")
    self.model.Params.PoolSearchMode = 2
    self.model.Params.PoolSolutions = maximum_solutions
    status, energy, row = self.separate(coefficients)
    if status != "optimal" or energy is None or row is None:
      self.model.Params.PoolSearchMode = 0
      return status, ()
    found: dict[tuple[int, ...], float] = {row: energy}
    for solution in range(self.model.SolCount):
      self.model.Params.SolutionNumber = solution
      candidate = tuple(
        int(variable.Xn > 0.5) for variable in self.variables
      )
      found[candidate] = _energy(coefficients, candidate)
    self.model.Params.PoolSearchMode = 0
    return "optimal", tuple(sorted(
      ((value, bits) for bits, value in found.items()),
      key=lambda item: item[0],
    ))


def synthesize_scalable_fixed_relation_qubo(
    predicate: Callable[..., bool] | Sequence[bool],
    input_count: int,
    auxiliary_truth_columns: Sequence[Sequence[int | bool]],
    *,
    time_limit: float | None = None,
    separator_time_limit: float | None = 60,
    maximum_iterations: int = 2000,
    max_denominator: int = 1_000_000,
    initial_coefficients: Sequence[int | float] | None = None,
    initial_cut_row_indices: Sequence[int] = (),
    seed_auxiliary_zero_rows: bool = True,
    seed_witness_neighbors: bool = True,
    separation_batch_size: int = 1,
    separation_neighborhood_radius: int = 0,
    progress: Callable[[dict[str, int | float | str]], None] | None = None,
) -> ScalableFixedRelationQubo:
  """Synthesize a QUBO for fixed dense witnesses by lazy row generation."""

  import gurobipy as gp
  from gurobipy import GRB

  table = _predicate_table(predicate, input_count)
  columns = tuple(
    tuple(map(int, column)) for column in auxiliary_truth_columns
  )
  if any(len(column) != 1 << input_count for column in columns):
    raise ValueError("every witness column must have 2**input_count rows")
  if any(value not in (0, 1) for column in columns for value in column):
    raise ValueError("witness columns must be Boolean")
  if maximum_iterations < 1:
    raise ValueError("maximum_iterations must be positive")
  if separation_batch_size < 1:
    raise ValueError("separation_batch_size must be positive")
  if separation_neighborhood_radius not in (0, 1, 2):
    raise ValueError("separation_neighborhood_radius must be 0, 1, or 2")

  auxiliary_count = len(columns)
  variable_count = input_count + auxiliary_count
  coefficient_count = qubo_coefficient_count(variable_count)
  if (
      initial_coefficients is not None
      and len(initial_coefficients) != coefficient_count
  ):
    raise ValueError("initial coefficients have the wrong dimension")
  fiber_size = 1 << auxiliary_count
  started = perf_counter()

  model = gp.Model("scalable-fixed-relation-exposure")
  model.Params.OutputFlag = 0
  model.Params.Threads = 1
  model.Params.Method = 1
  coefficients = tuple(
    model.addVar(lb=-GRB.INFINITY, name=f"q_{index}")
    for index in range(coefficient_count)
  )
  absolute = tuple(
    model.addVar(lb=0, name=f"aq_{index}")
    for index in range(coefficient_count)
  )
  center = (
    tuple(map(float, initial_coefficients))
    if initial_coefficients is not None
    else (0.0,) * coefficient_count
  )
  for coefficient, bound, target in zip(coefficients, absolute, center):
    model.addConstr(bound >= coefficient - target)
    model.addConstr(bound >= target - coefficient)
    coefficient.Start = target
  model.setObjective(gp.quicksum(absolute), GRB.MINIMIZE)

  feature_cache: dict[int, tuple[int, ...]] = {}

  def features(row_index: int) -> tuple[int, ...]:
    if row_index not in feature_cache:
      feature_cache[row_index] = qubo_features(
        _bits(row_index, variable_count)
      )
    return feature_cache[row_index]

  def expression(row_index: int):
    return gp.quicksum(
      coefficient
      for coefficient, active in zip(coefficients, features(row_index))
      if active
    )

  witness_rows: dict[int, int] = {}
  cut_rows: set[int] = set()
  for semantic, valid in enumerate(table):
    if not valid:
      continue
    auxiliary = 0
    for column in columns:
      auxiliary = (auxiliary << 1) | column[semantic]
    lifted = semantic * fiber_size + auxiliary
    witness_rows[semantic] = lifted
    model.addConstr(expression(lifted) == 0)

  def add_lower(row_index: int) -> None:
    if row_index in cut_rows or row_index in witness_rows.values():
      return
    semantic = row_index >> auxiliary_count
    model.addConstr(expression(row_index) >= (0 if table[semantic] else 1))
    cut_rows.add(row_index)

  for row in initial_cut_row_indices:
    if not 0 <= int(row) < 1 << variable_count:
      raise ValueError("an initial cut row lies outside the lifted cube")
    add_lower(int(row))
  if seed_auxiliary_zero_rows:
    for semantic in range(1 << input_count):
      add_lower(semantic * fiber_size)
  if seed_witness_neighbors:
    for lifted in witness_rows.values():
      auxiliary = lifted & (fiber_size - 1)
      semantic_part = lifted - auxiliary
      for coordinate in range(auxiliary_count):
        add_lower(
          semantic_part
          + (auxiliary ^ (1 << (auxiliary_count - 1 - coordinate)))
        )
  model.update()

  global_separator = _RelationSeparator(
    table, input_count, auxiliary_count,
    require_false=False, time_limit=separator_time_limit,
  )
  false_separator = _RelationSeparator(
    table, input_count, auxiliary_count,
    require_false=True, time_limit=separator_time_limit,
  )
  separator_calls = 0

  def row_index(bits: Sequence[int]) -> int:
    result = 0
    for bit in bits:
      result = (result << 1) | int(bit)
    return result

  if initial_coefficients is not None:
    initial = tuple(initial_coefficients)
    witnesses_zero = all(
      abs(_energy(initial, _bits(lifted, variable_count))) < 1e-9
      for lifted in witness_rows.values()
    )
    if witnesses_zero:
      accepted = True
      for separator, lower in (
          (global_separator, 0),
          (false_separator, 1),
      ):
        status, _energy_value, bits = separator.separate(initial)
        separator_calls += 1
        if status != "optimal" or bits is None:
          accepted = False
          break
        if _energy(initial, bits) < lower - 1e-9:
          add_lower(row_index(bits))
          accepted = False
          break
      if accepted:
        integers = tuple(map(int, initial))
        if all(float(value) == integer for value, integer in zip(
            initial, integers
        )):
          global_separator.model.dispose()
          false_separator.model.dispose()
          model.dispose()
          return ScalableFixedRelationQubo(
            "sat", input_count, auxiliary_count, integers, columns,
            0, len(cut_rows), separator_calls,
            tuple(sorted(cut_rows)), perf_counter() - started,
            "the supplied integer QUBO passed both optimal separators",
          )

  try:
    for iteration in range(1, maximum_iterations + 1):
      elapsed = perf_counter() - started
      if time_limit is not None:
        remaining = time_limit - elapsed
        if remaining <= 0:
          break
        model.Params.TimeLimit = max(0.01, remaining)
      model.optimize()
      if model.Status == GRB.INFEASIBLE:
        return ScalableFixedRelationQubo(
          "infeasible", input_count, auxiliary_count, None, columns,
          iteration, len(cut_rows), separator_calls,
          tuple(sorted(cut_rows)), perf_counter() - started,
          "the accumulated exact lifted rows exclude this fixed witness",
        )
      if model.Status not in (GRB.OPTIMAL, GRB.SUBOPTIMAL):
        break
      floating = tuple(value.X for value in coefficients)
      violations: list[int] = []
      for separator, lower in (
          (global_separator, 0.0),
          (false_separator, 1.0),
      ):
        if separation_batch_size == 1:
          status, energy, bits = separator.separate(floating)
          solutions = (
            () if energy is None or bits is None else ((energy, bits),)
          )
        else:
          status, solutions = separator.separate_many(
            floating, separation_batch_size
          )
        separator_calls += 1
        if status != "optimal" or not solutions:
          return ScalableFixedRelationQubo(
            "unknown", input_count, auxiliary_count, None, columns,
            iteration, len(cut_rows), separator_calls,
            tuple(sorted(cut_rows)), perf_counter() - started,
            "a binary-quadratic separator did not prove its optimum",
          )
        for energy, bits in solutions:
          if energy < lower - 1e-7:
            lifted = row_index(bits)
            if lifted not in cut_rows:
              add_lower(lifted)
              violations.append(lifted)
            if separation_neighborhood_radius:
              neighbors = {lifted}
              first_neighbors = {
                lifted ^ (1 << coordinate)
                for coordinate in range(variable_count)
              }
              neighbors.update(first_neighbors)
              if separation_neighborhood_radius == 2:
                for first in range(variable_count):
                  for second in range(first + 1, variable_count):
                    neighbors.add(
                      lifted ^ (1 << first) ^ (1 << second)
                    )
              for neighbor in neighbors:
                add_lower(neighbor)
        if violations:
          break
      if violations:
        if progress is not None:
          progress({
            "elapsed": perf_counter() - started,
            "iteration": iteration,
            "cuts": len(cut_rows),
            "separator_calls": separator_calls,
          })
        continue

      integers = _integer_coefficients(coefficients, max_denominator)
      exact_failed = False
      for separator, lower in (
          (global_separator, 0),
          (false_separator, 1),
      ):
        status, energy, bits = separator.separate(integers)
        separator_calls += 1
        if status != "optimal" or energy is None or bits is None:
          exact_failed = True
          break
        # Integer coefficients make the recomputed assignment energy exact.
        exact_energy = int(_energy(integers, bits))
        if exact_energy < lower:
          add_lower(row_index(bits))
          exact_failed = True
          break
      if exact_failed:
        continue
      if any(
          int(_energy(
            integers,
            _bits(lifted, variable_count),
          )) != 0
          for lifted in witness_rows.values()
      ):
        raise AssertionError("rational reconstruction moved a witness zero")
      return ScalableFixedRelationQubo(
        "sat", input_count, auxiliary_count, integers, columns,
        iteration, len(cut_rows), separator_calls,
        tuple(sorted(cut_rows)), perf_counter() - started,
        "integer coefficients passed both globally optimal separators",
      )
  finally:
    # Gurobi models release their native state when references disappear.
    global_separator.model.dispose()
    false_separator.model.dispose()
    model.dispose()

  return ScalableFixedRelationQubo(
    "unknown", input_count, auxiliary_count, None, columns,
    maximum_iterations, len(cut_rows), separator_calls,
    tuple(sorted(cut_rows)), perf_counter() - started,
    "scalable fixed-witness exposure reached its bound",
  )
