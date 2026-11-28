"""Lazy fixed-witness exposure for Boolean permutation graphs.

The semantic relation is ``y = permutation[x]`` for equally wide binary
words.  A continuous coefficient master sees only materialized lifted rows.
Two persistent binary quadratic separators then search the full lifted cube
for a negative row and for an invalid row below unit margin.  This avoids
materializing ``2**(2*w+m)`` assignments when testing structured auxiliary
functions for eight-bit inversion.

The discovery loop uses Gurobi.  Returned integer coefficients are rechecked
by two fresh, zero-gap global MIQP optimizations.  That is a strong candidate
certificate, but it is deliberately not labelled an independently
machine-checked exact proof; a SAT/PB proof-producing separator is the trusted
acceptance path still to be added for large lifts.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import gcd, lcm
from time import perf_counter
from typing import Callable, Sequence

from .atom_qubo import qubo_coefficient_count, qubo_features
from .refinement_cegar_qubo import (
  _basic_exact_farkas_support,
  _exact_farkas_support,
  _make_solver,
)

__all__ = [
  "PermutationExposureResult",
  "PermutationRefinementResult",
  "synthesize_one_bit_permutation_refinement",
  "synthesize_fixed_permutation_witness_qubo",
]


@dataclass(frozen=True)
class PermutationExposureResult:
  status: str
  word_bits: int
  auxiliary_count: int
  coefficients: tuple[int, ...] | None
  iterations: int
  cuts: int
  separator_calls: int
  cut_row_indices: tuple[int, ...]
  elapsed: float
  message: str


@dataclass(frozen=True)
class PermutationRefinementResult:
  status: str
  refinement_column: tuple[int, ...]
  conflicts: tuple[tuple[tuple[int, int], ...], ...]
  sat_iterations: int
  coefficient_checks: int
  lower_rows: int
  elapsed: float
  message: str


def _bits(value: int, width: int) -> tuple[int, ...]:
  return tuple((value >> shift) & 1 for shift in reversed(range(width)))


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


def _energy(
    coefficients: Sequence[int | float],
    row: Sequence[int],
) -> float:
  width = len(row)
  result = float(coefficients[0])
  result += sum(
    float(coefficient) * bit
    for coefficient, bit in zip(coefficients[1:1 + width], row)
  )
  position = 1 + width
  for first in range(width):
    for second in range(first + 1, width):
      result += (
        float(coefficients[position]) * row[first] * row[second]
      )
      position += 1
  return result


class _PermutationSeparator:
  def __init__(
      self,
      permutation: Sequence[int],
      auxiliary_count: int,
      *,
      require_invalid: bool,
      time_limit: float | None,
  ) -> None:
    import gurobipy as gp
    from gurobipy import GRB

    size = len(permutation)
    if size < 2 or size & (size - 1):
      raise ValueError("permutation size must be a power of two")
    self.word_bits = size.bit_length() - 1
    self.semantic_count = 2 * self.word_bits
    self.variable_count = self.semantic_count + auxiliary_count
    self._gp = gp
    self._grb = GRB
    self.model = gp.Model(
      "invalid-permutation-separator" if require_invalid
      else "global-permutation-nonnegative-separator"
    )
    self.model.Params.OutputFlag = 0
    self.model.Params.Threads = 0
    self.model.Params.NonConvex = 2
    self.model.Params.MIPGap = 0
    self.model.Params.FeasibilityTol = 1e-9
    self.model.Params.IntFeasTol = 1e-9
    if time_limit is not None:
      self.model.Params.TimeLimit = max(0.01, time_limit)
    self.variables = [
      self.model.addVar(vtype=GRB.BINARY, name=f"v_{index}")
      for index in range(self.variable_count)
    ]

    if require_invalid:
      # Exactly one selector is compatible with the input word.  Indicator
      # constraints then require at least one output mismatch for that input.
      selectors = [
        self.model.addVar(vtype=GRB.BINARY, name=f"input_{value}")
        for value in range(size)
      ]
      self.model.addConstr(gp.quicksum(selectors) == 1)
      for value, selector in enumerate(selectors):
        input_bits = _bits(value, self.word_bits)
        for bit, variable in zip(
            input_bits, self.variables[:self.word_bits]
        ):
          self.model.addConstr(selector <= (variable if bit else 1 - variable))
        output = _bits(int(permutation[value]), self.word_bits)
        mismatch = gp.quicksum(
          (1 - variable) if bit else variable
          for bit, variable in zip(
            output,
            self.variables[self.word_bits:self.semantic_count],
          )
        )
        self.model.addGenConstrIndicator(selector, True, mismatch >= 1)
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


def synthesize_one_bit_permutation_refinement(
    permutation: Sequence[int],
    scaffold_columns: Sequence[Sequence[int | bool]],
    *,
    initial_conflicts: Sequence[Sequence[tuple[int, int]]] = (),
    initial_cut_rows: Sequence[int] = (),
    seed_column: Sequence[int | bool] | None = None,
    sat_solver: str = "cadical",
    time_limit: float | None = None,
    maximum_iterations: int = 100_000,
    progress: Callable[[dict[str, int | float]], None] | None = None,
) -> PermutationRefinementResult:
  """Find one free witness bit passing exact local coefficient feasibility.

  This is the scalable front end for the 31+1 inversion experiment.  It never
  materializes the lifted cube.  Both possible zero witnesses and sampled
  false fibers are represented as exact moment rows; rows returned by the
  global separator can be inherited on later rounds.  Farkas certificates
  become partial SAT clauses over the
  256 refinement values.  A returned column is only a candidate for the
  global separator, while ``scaffold-unsat`` is a rigorous impossibility for
  every one-bit refinement under this sound row subset.
  """

  import gurobipy as gp
  from gurobipy import GRB

  permutation = tuple(map(int, permutation))
  size = len(permutation)
  if size < 2 or size & (size - 1):
    raise ValueError("permutation size must be a power of two")
  if sorted(permutation) != list(range(size)):
    raise ValueError("values must form a permutation")
  word_bits = size.bit_length() - 1
  semantic_count = 2 * word_bits
  scaffold = tuple(tuple(map(int, column)) for column in scaffold_columns)
  if any(len(column) != 1 << semantic_count for column in scaffold):
    raise ValueError("each scaffold column has the wrong length")
  if any(bit not in (0, 1) for column in scaffold for bit in column):
    raise ValueError("scaffold columns must be Boolean")
  auxiliary_count = len(scaffold) + 1
  variable_count = semantic_count + auxiliary_count
  coefficient_count = qubo_coefficient_count(variable_count)
  started = perf_counter()

  solver, actual_solver = _make_solver(sat_solver)
  positions = tuple(range(1, size + 1))
  solver.add_clause([-positions[0]])
  if seed_column is not None:
    if len(seed_column) != 1 << semantic_count:
      raise ValueError("the seed column has the wrong length")
    seed = tuple(map(int, seed_column))
    if any(bit not in (0, 1) for bit in seed):
      raise ValueError("the seed column must be Boolean")
    phases = []
    for input_value, output_value in enumerate(permutation):
      semantic_index = (input_value << word_bits) | output_value
      phases.append(
        positions[input_value] if seed[semantic_index]
        else -positions[input_value]
      )
    # The complement symmetry is fixed by forcing the first truth value to
    # zero.  Complement the phase vector if necessary so the seed remains in
    # the same orbit.
    if phases[0] > 0:
      phases = [-literal for literal in phases]
    solver.set_phases(phases)
  conflicts: list[tuple[tuple[int, int], ...]] = []
  for raw in initial_conflicts:
    choices = tuple(sorted((int(row), int(bit)) for row, bit in raw))
    solver.add_clause([
      -positions[row] if bit else positions[row] for row, bit in choices
    ])
    conflicts.append(choices)

  model = gp.Model("one-bit-permutation-local-refinement")
  model.Params.OutputFlag = 0
  model.Params.Threads = 1
  model.Params.Method = 1
  model.Params.DualReductions = 0
  model.Params.InfUnbdInfo = 1
  coefficients = [
    model.addVar(lb=-GRB.INFINITY, name=f"q_{index}")
    for index in range(coefficient_count)
  ]
  model.setObjective(0.0)

  def expression(row: Sequence[int]):
    features = qubo_features(tuple(row))
    return gp.quicksum(
      feature * coefficient
      for feature, coefficient in zip(features, coefficients)
      if feature
    )

  def row_index(row: Sequence[int]) -> int:
    result = 0
    for bit in row:
      result = (result << 1) | int(bit)
    return result

  def index_row(index: int) -> tuple[int, ...]:
    return _bits(int(index), variable_count)

  lower_constraints: dict[int, object] = {}
  lower_rows: dict[int, tuple[int, ...]] = {}
  lower_rhs: dict[int, int] = {}

  def add_lower(row: tuple[int, ...], rhs: int) -> None:
    index = row_index(row)
    if index in lower_constraints:
      if rhs > lower_rhs[index]:
        raise AssertionError("a row cannot be both valid and invalid")
      return
    lower_rows[index] = row
    lower_rhs[index] = rhs
    lower_constraints[index] = model.addConstr(
      expression(row) >= rhs, name=f"lower_{index}"
    )

  witness_rows: dict[tuple[int, int], tuple[int, ...]] = {}
  witness_indices: dict[int, tuple[int, int]] = {}
  for input_value, output_value in enumerate(permutation):
    semantic = _bits(input_value, word_bits) + _bits(
      output_value, word_bits
    )
    semantic_index = (input_value << word_bits) | output_value
    base = tuple(column[semantic_index] for column in scaffold)
    for bit in (0, 1):
      witness = semantic + base + (bit,)
      witness_rows[input_value, bit] = witness
      witness_indices[row_index(witness)] = (input_value, bit)
      add_lower(witness, 0)

    false_output = output_value ^ 1
    false_semantic = (
      _bits(input_value, word_bits) + _bits(false_output, word_bits)
    )
    false_index = (input_value << word_bits) | false_output
    false_base = tuple(column[false_index] for column in scaffold)
    for bit in (0, 1):
      false_row = false_semantic + false_base + (bit,)
      add_lower(false_row, 1)
  for index in initial_cut_rows:
    row = index_row(index)
    input_value = row_index(row[:word_bits])
    output_value = row_index(row[word_bits:semantic_count])
    add_lower(row, int(output_value != permutation[input_value]))

  upper_constraints = {}
  for input_value in range(size):
    for bit in (0, 1):
      upper_constraints[input_value, bit] = model.addConstr(
        expression(witness_rows[input_value, bit]) <= GRB.INFINITY,
        name=f"upper_{input_value}_{bit}",
      )
  model.update()

  completed = 0
  checks = 0
  try:
    for iteration in range(1, maximum_iterations + 1):
      completed = iteration
      if time_limit is not None and perf_counter() - started >= time_limit:
        break
      if not solver.solve():
        return PermutationRefinementResult(
          "scaffold-unsat", (), tuple(conflicts), iteration, checks,
          len(lower_constraints), perf_counter() - started,
          f"{actual_solver} excluded every one-bit refinement",
        )
      positive = {literal for literal in solver.get_model() if literal > 0}
      selected = tuple(int(position in positive) for position in positions)
      for input_value, bit in enumerate(selected):
        upper_constraints[input_value, bit].RHS = 0
        upper_constraints[input_value, 1 - bit].RHS = GRB.INFINITY
      if time_limit is not None:
        model.Params.TimeLimit = max(
          0.01, time_limit - (perf_counter() - started)
        )
      model.optimize()
      checks += 1
      if model.Status in (GRB.OPTIMAL, GRB.SUBOPTIMAL):
        return PermutationRefinementResult(
          "candidate", selected, tuple(conflicts), iteration, checks,
          len(lower_constraints), perf_counter() - started,
          "the refinement passes the exact local moment-row system",
        )
      if model.Status != GRB.INFEASIBLE:
        break

      active = []
      for index, constraint in lower_constraints.items():
        dual = float(constraint.FarkasDual)
        if dual:
          active.append((
            "lower", index, qubo_features(lower_rows[index]), dual,
            lower_rhs[index],
          ))
      for input_value, bit in enumerate(selected):
        constraint = upper_constraints[input_value, bit]
        dual = float(constraint.FarkasDual)
        if dual:
          row = witness_rows[input_value, bit]
          active.append((
            "upper", row_index(row), qubo_features(row), dual, 0,
          ))
      if progress is not None:
        progress({
          "iteration": iteration,
          "conflicts": len(conflicts),
          "choice_width": 0,
          "lower_rows": len(lower_constraints),
          "farkas_support": len(active),
          "elapsed": perf_counter() - started,
        })
      support = _exact_farkas_support(active, coefficient_count)
      if support is None:
        # An IIS often removes numerical degeneracy from a broad dual ray,
        # but computing it is much more expensive.  Use it only as fallback.
        model.computeIIS()
        active = []
        for index, constraint in lower_constraints.items():
          if constraint.IISConstr:
            active.append((
              "lower", index, qubo_features(lower_rows[index]), 1.0,
              lower_rhs[index],
            ))
        for input_value, bit in enumerate(selected):
          constraint = upper_constraints[input_value, bit]
          if constraint.IISConstr:
            row = witness_rows[input_value, bit]
            active.append((
              "upper", row_index(row), qubo_features(row), 1.0, 0,
            ))
        if progress is not None:
          progress({
            "iteration": iteration,
            "conflicts": len(conflicts),
            "choice_width": 0,
            "lower_rows": len(lower_constraints),
            "iis_support": len(active),
            "elapsed": perf_counter() - started,
          })
        support = _exact_farkas_support(active, coefficient_count)
        if support is None:
          support = _basic_exact_farkas_support(active, coefficient_count)
      if support is None:
        return PermutationRefinementResult(
          "unknown", (), tuple(conflicts), iteration, checks,
          len(lower_constraints), perf_counter() - started,
          "could not reconstruct an exact local Farkas conflict",
        )
      upper_rows, _ = support
      choices = tuple(sorted(
        witness_indices[index] for index in upper_rows
      ))
      solver.add_clause([
        -positions[row] if bit else positions[row]
        for row, bit in choices
      ])
      conflicts.append(choices)
      if progress is not None:
        progress({
          "iteration": iteration,
          "conflicts": len(conflicts),
          "choice_width": len(choices),
          "lower_rows": len(lower_constraints),
          "elapsed": perf_counter() - started,
        })
    return PermutationRefinementResult(
      "unknown", (), tuple(conflicts), completed, checks,
      len(lower_constraints), perf_counter() - started,
      "one-bit local refinement reached its time or iteration bound",
    )
  finally:
    solver.delete()
    model.dispose()


def synthesize_fixed_permutation_witness_qubo(
    permutation: Sequence[int],
    auxiliary_truth_columns: Sequence[Sequence[int | bool]],
    *,
    time_limit: float | None = None,
    separator_time_limit: float | None = 60,
    maximum_iterations: int = 2000,
    neighborhood_radius_one: bool = True,
    max_denominator: int = 1_000_000,
    initial_cut_rows: Sequence[int] = (),
    progress: Callable[[dict[str, int | float | str]], None] | None = None,
) -> PermutationExposureResult:
  """Search a direct QUBO for fixed witnesses of a permutation graph."""

  import gurobipy as gp
  from gurobipy import GRB

  permutation = tuple(map(int, permutation))
  size = len(permutation)
  if size < 2 or size & (size - 1):
    raise ValueError("permutation size must be a power of two")
  if sorted(permutation) != list(range(size)):
    raise ValueError("values must form a permutation")
  word_bits = size.bit_length() - 1
  semantic_count = 2 * word_bits
  columns = tuple(
    tuple(map(int, column)) for column in auxiliary_truth_columns
  )
  if any(len(column) != 1 << semantic_count for column in columns):
    raise ValueError("each column must contain 2**(2*word_bits) values")
  if any(bit not in (0, 1) for column in columns for bit in column):
    raise ValueError("auxiliary columns must be Boolean")
  auxiliary_count = len(columns)
  variable_count = semantic_count + auxiliary_count
  coefficient_count = qubo_coefficient_count(variable_count)
  started = perf_counter()

  model = gp.Model("scalable-fixed-permutation-exposure")
  model.Params.OutputFlag = 0
  model.Params.Threads = 0
  coefficients = [
    model.addVar(lb=-GRB.INFINITY, name=f"q_{index}")
    for index in range(coefficient_count)
  ]
  absolute = [
    model.addVar(lb=0, name=f"aq_{index}")
    for index in range(coefficient_count)
  ]
  for value, bound in zip(coefficients, absolute):
    model.addConstr(bound >= value)
    model.addConstr(bound >= -value)

  def expression(row: Sequence[int]):
    return gp.quicksum(
      feature * coefficient
      for feature, coefficient in zip(
        qubo_features(tuple(row)), coefficients
      )
      if feature
    )

  def row_index(row: Sequence[int]) -> int:
    result = 0
    for bit in row:
      result = (result << 1) | int(bit)
    return result

  def index_row(index: int) -> tuple[int, ...]:
    if not 0 <= index < 1 << variable_count:
      raise ValueError("an inherited cut is outside the lifted cube")
    return _bits(index, variable_count)

  def valid(row: Sequence[int]) -> bool:
    input_value = row_index(row[:word_bits])
    output_value = row_index(row[word_bits:semantic_count])
    return output_value == permutation[input_value]

  cut_rows: set[tuple[int, ...]] = set()

  def add_cut(row: tuple[int, ...]) -> None:
    if row in cut_rows:
      return
    model.addConstr(expression(row) >= (0 if valid(row) else 1))
    cut_rows.add(row)

  for input_value, output_value in enumerate(permutation):
    semantic = _bits(input_value, word_bits) + _bits(
      output_value, word_bits
    )
    semantic_index = (input_value << word_bits) | output_value
    auxiliary = tuple(
      column[semantic_index] for column in columns
    )
    witness = semantic + auxiliary
    model.addConstr(expression(witness) == 0)
    if neighborhood_radius_one:
      for index in range(auxiliary_count):
        neighbor = list(witness)
        neighbor[semantic_count + index] ^= 1
        add_cut(tuple(neighbor))
    false_output = output_value ^ 1
    add_cut(
      _bits(input_value, word_bits)
      + _bits(false_output, word_bits)
      + auxiliary
    )
  for inherited in initial_cut_rows:
    add_cut(index_row(int(inherited)))
  model.setObjective(gp.quicksum(absolute), GRB.MINIMIZE)

  global_separator = _PermutationSeparator(
    permutation, auxiliary_count,
    require_invalid=False, time_limit=separator_time_limit,
  )
  invalid_separator = _PermutationSeparator(
    permutation, auxiliary_count,
    require_invalid=True, time_limit=separator_time_limit,
  )
  separator_calls = 0

  def add_neighborhood(row: tuple[int, ...]) -> None:
    add_cut(row)
    if not neighborhood_radius_one:
      return
    for index in range(variable_count):
      neighbor = list(row)
      neighbor[index] ^= 1
      add_cut(tuple(neighbor))

  completed = 0
  for iteration in range(1, maximum_iterations + 1):
    completed = iteration
    if time_limit is not None:
      remaining = time_limit - (perf_counter() - started)
      if remaining <= 0:
        break
      model.Params.TimeLimit = max(0.01, remaining)
    model.optimize()
    if model.Status == GRB.INFEASIBLE:
      return PermutationExposureResult(
        "infeasible", word_bits, auxiliary_count, None,
        iteration, len(cut_rows), separator_calls,
        tuple(sorted(row_index(row) for row in cut_rows)),
        perf_counter() - started,
        "materialized exact rows exclude this fixed witness",
      )
    if model.Status not in (GRB.OPTIMAL, GRB.SUBOPTIMAL):
      break
    floating = tuple(value.X for value in coefficients)

    status, value, row = global_separator.separate(floating)
    separator_calls += 1
    if status == "unknown":
      break
    if value is not None and value < -1e-7 and row is not None:
      add_neighborhood(row)
      if progress is not None:
        progress({
          "iteration": iteration,
          "kind": "negative",
          "cuts": len(cut_rows),
          "separator_calls": separator_calls,
          "elapsed": perf_counter() - started,
        })
      continue
    if status != "optimal":
      break

    status, value, row = invalid_separator.separate(floating)
    separator_calls += 1
    if status == "unknown":
      break
    if value is not None and value < 1 - 1e-7 and row is not None:
      add_neighborhood(row)
      if progress is not None:
        progress({
          "iteration": iteration,
          "kind": "invalid-margin",
          "cuts": len(cut_rows),
          "separator_calls": separator_calls,
          "elapsed": perf_counter() - started,
        })
      continue
    if status != "optimal":
      break

    integers = _integer_coefficients(coefficients, max_denominator)
    exact_global = global_separator.separate(integers)
    exact_invalid = invalid_separator.separate(integers)
    separator_calls += 2
    if (
      exact_global[0] == "optimal"
      and exact_invalid[0] == "optimal"
      and exact_global[1] is not None and exact_global[1] >= 0
      and exact_invalid[1] is not None and exact_invalid[1] >= 1
    ):
      return PermutationExposureResult(
        "candidate", word_bits, auxiliary_count, integers,
        iteration, len(cut_rows), separator_calls,
        tuple(sorted(row_index(row) for row in cut_rows)),
        perf_counter() - started,
        "integer QUBO passed two zero-gap global MIQP separators; "
        "independent SAT/PB proof is still required",
      )
    for exact in (exact_global, exact_invalid):
      if exact[2] is not None:
        add_neighborhood(exact[2])

  return PermutationExposureResult(
    "unknown", word_bits, auxiliary_count, None,
    completed, len(cut_rows), separator_calls,
    tuple(sorted(row_index(row) for row in cut_rows)),
    perf_counter() - started,
    "lazy fixed-witness exposure reached a time or iteration bound",
  )
