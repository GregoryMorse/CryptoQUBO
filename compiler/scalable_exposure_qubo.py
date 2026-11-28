"""Lazy fixed-witness exposure for multiplication beyond exhaustive cubes.

The coefficient master is a continuous LP.  Two persistent binary quadratic
separators search for (1) any negative lifted row and (2) any nonpositive row
whose semantic bits are not a multiplication tuple.  Only violating rows are
materialized in the LP.  A reported construction is rationally reconstructed;
Gurobi is used to discover candidates, not as the final exact checker.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import gcd, lcm
from time import perf_counter
from typing import Callable, Sequence

from .atom_qubo import qubo_coefficient_count, qubo_features

__all__ = [
  "ScalableExposureResult",
  "synthesize_fixed_multiplication_witness_qubo",
  "verify_fixed_multiplication_qubo_exhaustive",
]


@dataclass(frozen=True)
class ScalableExposureResult:
  status: str
  first_bits: int
  second_bits: int
  auxiliary_count: int
  coefficients: tuple[int, ...] | None
  iterations: int
  cuts: int
  separator_calls: int
  cut_row_indices: tuple[int, ...]
  iis_witnesses: tuple[tuple[int, int], ...]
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


def _energy(coefficients: Sequence[int | float], row: Sequence[int]) -> float:
  result = float(coefficients[0])
  width = len(row)
  result += sum(float(value) * bit for value, bit in zip(
    coefficients[1:1 + width], row
  ))
  position = 1 + width
  for first in range(width):
    for second in range(first + 1, width):
      result += float(coefficients[position]) * row[first] * row[second]
      position += 1
  return result


class _QuboSeparator:
  def __init__(
      self,
      first_bits: int,
      second_bits: int,
      auxiliary_count: int,
      *,
      require_invalid: bool,
      time_limit: float | None,
  ) -> None:
    import gurobipy as gp
    from gurobipy import GRB

    self._gp = gp
    self._grb = GRB
    self.first_bits = first_bits
    self.second_bits = second_bits
    self.product_bits = first_bits + second_bits
    self.semantic_count = 2 * self.product_bits
    self.variable_count = self.semantic_count + auxiliary_count
    self.model = gp.Model(
      "invalid-multiplication-separator" if require_invalid
      else "global-nonnegative-separator"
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
      left = gp.quicksum(
        (1 << (first_bits - 1 - index)) * self.variables[index]
        for index in range(first_bits)
      )
      right = gp.quicksum(
        (1 << (second_bits - 1 - index))
        * self.variables[first_bits + index]
        for index in range(second_bits)
      )
      output_start = self.product_bits
      output = gp.quicksum(
        (1 << (self.product_bits - 1 - index))
        * self.variables[output_start + index]
        for index in range(self.product_bits)
      )
      product = gp.QuadExpr()
      for first in range(first_bits):
        for second in range(second_bits):
          weight = 1 << (
            first_bits - 1 - first + second_bits - 1 - second
          )
          product += (
            weight * self.variables[first]
            * self.variables[first_bits + second]
          )
      direction = self.model.addVar(vtype=GRB.BINARY, name="direction")
      difference = product - output
      maximum = (1 << self.product_bits) + (
        (1 << first_bits) - 1
      ) * ((1 << second_bits) - 1)
      self.model.addQConstr(
        difference >= 1 - maximum * (1 - direction)
      )
      self.model.addQConstr(
        -difference >= 1 - maximum * direction
      )
    self.model.update()

  def separate(
      self, coefficients: Sequence[int | float]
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
            float(coefficient) * self.variables[first]
            * self.variables[second]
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


def verify_fixed_multiplication_qubo_exhaustive(
    first_bits: int,
    second_bits: int,
    auxiliary_count: int,
    coefficients: Sequence[int],
    witness_functions: Sequence[Callable[[int, int], int | bool]] = (),
    *,
    batch_size: int = 64,
) -> tuple[bool, str]:
  """Exactly verify the full lifted cube with bounded-memory meet-in-middle.

  The verifier still checks every one of the ``2**(n+m)`` assignments, but it
  never materializes that cube.  Splitting the auxiliary bits in half turns
  each semantic batch into a small ``2**floor(m/2)`` by
  ``2**ceil(m/2)`` integer energy tensor.  This is the trusted acceptance
  path for 4-by-4 candidates; no floating optimum or MIP bound is trusted.
  """

  import numpy as np

  product_bits = first_bits + second_bits
  semantic_count = 2 * product_bits
  variable_count = semantic_count + auxiliary_count
  expected = qubo_coefficient_count(variable_count)
  if len(coefficients) != expected:
    return False, "coefficient dimension is incorrect"
  if batch_size < 1:
    raise ValueError("batch_size must be positive")
  if sum(abs(int(value)) for value in coefficients) > np.iinfo(np.int64).max:
    return False, "coefficient magnitude exceeds the exact int64 verifier"

  linear = np.asarray(
    coefficients[1:1 + variable_count], dtype=np.int64
  )
  pairs = np.zeros((variable_count, variable_count), dtype=np.int64)
  position = 1 + variable_count
  for first in range(variable_count):
    for second in range(first + 1, variable_count):
      pairs[first, second] = int(coefficients[position])
      position += 1

  left_count = auxiliary_count // 2
  right_count = auxiliary_count - left_count

  def assignments(width: int):
    indices = np.arange(1 << width, dtype=np.uint64)
    if width == 0:
      return np.zeros((1, 0), dtype=np.int64)
    return ((indices[:, None] >> np.arange(
      width - 1, -1, -1, dtype=np.uint64
    )) & 1).astype(np.int64)

  left = assignments(left_count)
  right = assignments(right_count)
  aux_pairs = pairs[semantic_count:, semantic_count:]
  left_within = np.zeros(len(left), dtype=np.int64)
  for first in range(left_count):
    for second in range(first + 1, left_count):
      left_within += (
        aux_pairs[first, second] * left[:, first] * left[:, second]
      )
  right_within = np.zeros(len(right), dtype=np.int64)
  for first in range(right_count):
    for second in range(first + 1, right_count):
      right_within += (
        aux_pairs[left_count + first, left_count + second]
        * right[:, first] * right[:, second]
      )
  cross = (
    left @ aux_pairs[:left_count, left_count:] @ right.T
    if left_count and right_count
    else np.zeros((len(left), len(right)), dtype=np.int64)
  )
  fixed_aux = (
    left_within[:, None] + right_within[None, :] + cross
  )
  semantic_aux = pairs[:semantic_count, semantic_count:]
  semantic_pairs = pairs[:semantic_count, :semantic_count]
  semantic_weights = np.asarray(
    [
      *(1 << shift for shift in reversed(range(first_bits))),
      *(1 << shift for shift in reversed(range(second_bits))),
      *(1 << shift for shift in reversed(range(product_bits))),
    ],
    dtype=np.int64,
  )

  for start in range(0, 1 << semantic_count, batch_size):
    stop = min(1 << semantic_count, start + batch_size)
    indices = np.arange(start, stop, dtype=np.uint64)
    semantic = ((indices[:, None] >> np.arange(
      semantic_count - 1, -1, -1, dtype=np.uint64
    )) & 1).astype(np.int64)
    semantic_energy = np.full(
      len(semantic), int(coefficients[0]), dtype=np.int64
    ) + semantic @ linear[:semantic_count]
    for first in range(semantic_count):
      for second in range(first + 1, semantic_count):
        coefficient = semantic_pairs[first, second]
        if coefficient:
          semantic_energy += (
            coefficient * semantic[:, first] * semantic[:, second]
          )
    fields = linear[semantic_count:] + semantic @ semantic_aux
    left_energy = fields[:, :left_count] @ left.T
    right_energy = fields[:, left_count:] @ right.T
    energies = (
      semantic_energy[:, None, None]
      + left_energy[:, :, None]
      + right_energy[:, None, :]
      + fixed_aux[None, :, :]
    )
    minima = energies.min(axis=(1, 2))
    first_value = semantic[:, :first_bits] @ semantic_weights[:first_bits]
    second_value = (
      semantic[:, first_bits:product_bits]
      @ semantic_weights[first_bits:product_bits]
    )
    output_value = (
      semantic[:, product_bits:]
      @ semantic_weights[product_bits:]
    )
    valid = first_value * second_value == output_value
    if np.any(minima < 0):
      return False, "the QUBO has a negative lifted row"
    if np.any((minima == 0) != valid):
      return False, "the projected zero set is not multiplication"

  if witness_functions:
    if len(witness_functions) != auxiliary_count:
      return False, "witness-function count is incorrect"
    for left_value in range(1 << first_bits):
      for right_value in range(1 << second_bits):
        semantic = (
          _bits(left_value, first_bits)
          + _bits(right_value, second_bits)
          + _bits(left_value * right_value, product_bits)
        )
        auxiliary = tuple(
          int(function(left_value, right_value))
          for function in witness_functions
        )
        if _energy(coefficients, semantic + auxiliary) != 0:
          return False, "a supplied witness does not have zero energy"
  return True, "exact chunked exhaustive verification passed"


def synthesize_fixed_multiplication_witness_qubo(
    first_bits: int,
    second_bits: int,
    witness_functions: Sequence[Callable[[int, int], int | bool]],
    *,
    time_limit: float | None = None,
    separator_time_limit: float | None = 60,
    maximum_iterations: int = 2000,
    neighborhood_radius_one: bool = True,
    max_denominator: int = 1_000_000,
    initial_cut_rows: Sequence[int] = (),
    progress: Callable[[dict[str, int | float | str]], None] | None = None,
    compute_iis: bool = True,
) -> ScalableExposureResult:
  """Search a fixed multiplication witness without materializing its cube."""

  import gurobipy as gp
  from gurobipy import GRB

  if first_bits <= 0 or second_bits <= 0:
    raise ValueError("factor widths must be positive")
  product_bits = first_bits + second_bits
  semantic_count = 2 * product_bits
  auxiliary_count = len(witness_functions)
  variable_count = semantic_count + auxiliary_count
  coefficient_count = qubo_coefficient_count(variable_count)
  started = perf_counter()

  model = gp.Model("scalable-fixed-witness-exposure")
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
      for feature, coefficient in zip(qubo_features(tuple(row)), coefficients)
      if feature
    )

  def semantic_valid(row: Sequence[int]) -> bool:
    left = sum(bit << shift for bit, shift in zip(
      row[:first_bits], reversed(range(first_bits))
    ))
    right = sum(bit << shift for bit, shift in zip(
      row[first_bits:product_bits], reversed(range(second_bits))
    ))
    output = sum(bit << shift for bit, shift in zip(
      row[product_bits:semantic_count], reversed(range(product_bits))
    ))
    return left * right == output

  cut_rows: set[tuple[int, ...]] = set()

  def row_index(row: Sequence[int]) -> int:
    result = 0
    for bit in row:
      result = (result << 1) | int(bit)
    return result

  def index_row(index: int) -> tuple[int, ...]:
    if not 0 <= index < 1 << variable_count:
      raise ValueError("an inherited cut row is outside the lifted cube")
    return tuple(
      (index >> shift) & 1 for shift in reversed(range(variable_count))
    )

  def add_cut(row: tuple[int, ...]) -> None:
    if row in cut_rows:
      return
    model.addConstr(expression(row) >= (0 if semantic_valid(row) else 1))
    cut_rows.add(row)

  # Exact zero witnesses, their one-bit auxiliary neighborhood, and one
  # nearby false product value per operand pair give the first LP useful
  # geometry before the expensive global separators are called.
  witness_constraints = {}
  for left in range(1 << first_bits):
    for right in range(1 << second_bits):
      product_value = left * right
      semantic = (
        _bits(left, first_bits)
        + _bits(right, second_bits)
        + _bits(product_value, product_bits)
      )
      auxiliary = tuple(int(function(left, right)) for function in witness_functions)
      if any(value not in (0, 1) for value in auxiliary):
        raise ValueError("witness functions must be Boolean")
      witness = semantic + auxiliary
      witness_constraints[left, right] = model.addConstr(
        expression(witness) == 0, name=f"witness_{left}_{right}"
      )
      if neighborhood_radius_one:
        for index in range(auxiliary_count):
          neighbor = list(witness)
          neighbor[semantic_count + index] ^= 1
          add_cut(tuple(neighbor))
      false_output = (product_value + 1) & ((1 << product_bits) - 1)
      add_cut(
        _bits(left, first_bits) + _bits(right, second_bits)
        + _bits(false_output, product_bits) + auxiliary
      )
  for inherited in initial_cut_rows:
    add_cut(index_row(int(inherited)))
  model.setObjective(gp.quicksum(absolute), GRB.MINIMIZE)

  global_separator = _QuboSeparator(
    first_bits, second_bits, auxiliary_count,
    require_invalid=False, time_limit=separator_time_limit,
  )
  invalid_separator = _QuboSeparator(
    first_bits, second_bits, auxiliary_count,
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
      if compute_iis:
        model.computeIIS()
        iis_witnesses = tuple(sorted(
          pair for pair, constraint in witness_constraints.items()
          if constraint.IISConstr
        ))
      else:
        iis_witnesses = ()
      return ScalableExposureResult(
        "infeasible", first_bits, second_bits, auxiliary_count, None,
        iteration, len(cut_rows), separator_calls,
        tuple(sorted(row_index(row) for row in cut_rows)),
        iis_witnesses,
        perf_counter() - started,
        "the materialized exact rows already exclude this fixed witness",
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
          "iteration": iteration, "kind": "negative",
          "cuts": len(cut_rows), "separator_calls": separator_calls,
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
          "iteration": iteration, "kind": "invalid-margin",
          "cuts": len(cut_rows), "separator_calls": separator_calls,
          "elapsed": perf_counter() - started,
        })
      continue
    if status != "optimal":
      break

    integers = _integer_coefficients(coefficients, max_denominator)
    # Re-run both complete separators on the exact reconstructed integers.
    exact_global = global_separator.separate(integers)
    exact_invalid = invalid_separator.separate(integers)
    separator_calls += 2
    if (
      exact_global[0] == "optimal"
      and exact_invalid[0] == "optimal"
      and exact_global[1] is not None and exact_global[1] >= 0
      and exact_invalid[1] is not None and exact_invalid[1] >= 1
    ):
      verified, verification_message = (
        verify_fixed_multiplication_qubo_exhaustive(
          first_bits,
          second_bits,
          auxiliary_count,
          integers,
          witness_functions,
        )
      )
      if verified:
        return ScalableExposureResult(
          "sat", first_bits, second_bits, auxiliary_count, integers,
          iteration, len(cut_rows), separator_calls,
          tuple(sorted(row_index(row) for row in cut_rows)),
          (),
          perf_counter() - started,
          verification_message,
        )
    for exact in (exact_global, exact_invalid):
      if exact[2] is not None:
        add_neighborhood(exact[2])

  return ScalableExposureResult(
    "unknown", first_bits, second_bits, auxiliary_count, None,
    completed, len(cut_rows), separator_calls,
    tuple(sorted(row_index(row) for row in cut_rows)),
    (),
    perf_counter() - started,
    "lazy fixed-witness exposure reached a time or iteration bound",
  )
